"""VTP simulation driver: one coupled step = insertion, material update, tack and welds, mechanics, heat.

Order within a step (staggered coupling, one pass):
  1. material enters at the nozzle (insertion keeps every per-vertex array in step);
  2. relaxation times and the solid-mode modulus follow temperature and solid fraction (material card);
  3. tack switches on for hot vertices near the bed; welds form between touching strands whose interface
     (the mean of the two skins) is hot enough, hold from first contact, and grow necks and heal;
  4. the implicit mechanical step (Newton, intersection-free line search);
  5. the thermal step on the new geometry, with conduction through welds and into the bed;
  6. refinement of stretched edges, again keeping all per-vertex arrays in step.
Every vertex records its deposition time (when it left the nozzle), which the M5 tangling metrics use.
"""
from __future__ import annotations

import json
import math
import pickle
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import h5py
import numpy as np

from . import thermal as thermal_mod
from .contact import NozzleCollider, PlaneContact, TubeContact as SelfContact
from .material import MaterialCard
from .nozzle import NozzleFeeder
from .solver import Stepper
from .active_set import prescribed_for_static, static_vertices
from .welding import Welds


@dataclass
class VTPConfig:
    material: str
    thread_radius: float = 2.5e-4      # m, radius after die swell
    h0_over_radius: float = 0.2        # inserted edge length / radius (0.05 mm at r = 0.25 mm)
    max_edge_factor: float = 2.0
    min_edge_factor: float = 0.4
    dt: float = 8e-4                   # s (two steps per inserted vertex at 30 mm/s)
    T_nozzle: float = 483.15           # K
    T_bed: float = 333.15              # K
    T_air: float = 298.15              # K
    air_speed: float = 0.0             # m/s (part-cooling fan)
    mu_bed: float = 0.5
    dhat_over_radius: float = 0.02
    newton_tol: float = 1e-3
    shells: int = 1
    h_contact: float = 2000.0          # W/m^2/K, weld and bed contact conductance (placeholder)
    weld_attach_stiffness: float | None = None  # N/m a weld has from first contact; None: carry the weight
                                                # of 20 radii of thread within half the barrier range
    max_pile_fraction: float | None = 0.5  # stop when thread laid earlier, under the nozzle, rises to within
                                           # (1 - this) of the starting stand-off below the exit (the nozzle
                                           # would bury itself in its pile); None disables the stop
    nozzle_collider: bool = True       # the nozzle tip (flat face and cone) keeps deposited thread out
    nozzle_tip_radius: float = 5e-4    # m, flat face at the exit (placeholder: about 1 mm across for a 0.4 mm nozzle)
    nozzle_cone_half_angle_deg: float = 45.0  # cone half-angle from the axis (placeholder; measure the nozzle)
    nozzle_body_radius: float = 3e-3   # m, where the cone meets the nozzle body
    nozzle_dhat_over_radius: float = 0.08     # nozzle barrier range / thread radius
    nozzle_exempt_over_radius: float = 2.8    # extrudate within this arc length of the exit is exempt; straight
                                              # extrudate must clear the stub (stub + 2 r + dhat)
    k_adh: float = 0.0                 # tack well stiffness (N/m); 0 disables tack
    d_adh_over_radius: float = 0.05
    save_every: float = 0.01           # s, decimated history (100 Hz)
    checkpoint_minutes: float = 15.0
    active_set: bool = True
    static_chi: float = 0.95           # solid fraction above which thread may turn static
    static_speed: float = 1e-4         # m/s
    static_reach_over_radius: float = 8.0  # keep thread within this distance of moving material dynamic
    seed: int = 0


class VTPSimulation:
    def __init__(self, cfg: VTPConfig, nozzle, out: Path | None = None, verbose=True):
        self.cfg = cfg
        self.card = MaterialCard.load(cfg.material)
        self.nozzle = nozzle
        self.out = Path(out) if out else None
        self.verbose = verbose
        r0 = cfg.thread_radius
        self.h0 = cfg.h0_over_radius * r0
        E, G, lam = self.card.rod_moduli()
        self.rod = NozzleFeeder.initial_rod(nozzle, self.h0, 4, radius=r0, density=self.card.density,
                                            E=E, G=G, relax=lam, conserve_volume=True)
        self.feeder = NozzleFeeder(self.rod, nozzle, self.h0)
        self.rod.contact_radius = r0
        props = self.card.thermal_props(T_air=cfg.T_air, T_room=cfg.T_air)
        self.thermal = thermal_mod.ThermalState.uniform(self.rod.n, cfg.T_nozzle, shells=cfg.shells, props=props)
        self.dhat = cfg.dhat_over_radius * r0
        # barrier sized to carry the weight of 20 radii of thread per contact pair at half its range
        weight = self.card.density * 9.81 * math.pi * r0**2 * 20 * r0
        # a new weld holds that load within half the barrier range: hot contacts attach before necks grow
        k_attach = cfg.weld_attach_stiffness if cfg.weld_attach_stiffness is not None else weight / (0.5 * self.dhat)
        self.welds = Welds(exclude=int(math.ceil(math.pi * r0 / self.h0)) + 2, k_attach=k_attach,
                           t_full=self.card.weld_full_heal_time, strength=self.card.weld_strength)
        self.sc = SelfContact(thickness=2 * r0, dhat=self.dhat, kappa=1.0)
        kappa = self.sc.kappa_for_load(weight)
        self.sc.kappa = kappa
        self.sc.set_topology(self.rod.x, edge_len=self.h0)
        self.plane = PlaneContact(z0=0.0, dhat=self.dhat, kappa=weight / self.dhat, mu=cfg.mu_bed, eps_v=1e-3)
        self.plane.k_adh = cfg.k_adh
        self.plane.d_adh = cfg.d_adh_over_radius * r0
        extras = [self.welds]
        self.collider = None
        if cfg.nozzle_collider:
            dhat_n = cfg.nozzle_dhat_over_radius * r0
            exempt = cfg.nozzle_exempt_over_radius * r0
            stub = 2.0 * self.h0                       # the clamped edge's longest length below the exit
            if not exempt > stub + 2.0 * r0 + dhat_n:
                raise ValueError(f"nozzle exempt length {exempt:.3g} m must exceed the clamped edge's reach "
                                 f"{stub + 2.0 * r0 + dhat_n:.3g} m, or straight extrudate starts inside the stub")
            # the clamped edge leaves thread contact; the collider's stub keeps older thread a thickness from it
            self.collider = NozzleCollider(cfg.nozzle_tip_radius, math.radians(cfg.nozzle_cone_half_angle_deg),
                                           cfg.nozzle_body_radius, radius=r0, dhat=dhat_n, kappa=weight / dhat_n,
                                           exempt_length=exempt, axis=nozzle.direction(0.0), stub_length=stub)
            self.sc.inactive_tail = 2
            extras.append(self.collider)
        self.stepper = Stepper(self.rod, h=cfg.dt, self_contact=self.sc, plane=self.plane,
                               tol_x=cfg.newton_tol * self.h0, extras=extras)
        self.t = 0.0
        self.H_ref = float(nozzle.position(0.0)[2] - self.plane.z0)  # starting stand-off of the exit above the bed
        self.stopped = None
        self.birth = np.zeros(self.rod.n)
        self.frames = []
        self._last_ckpt = time.perf_counter()

    # ---------------------------------------------------------------- per-vertex array maintenance

    def _on_insert(self, n_old):
        self.thermal.insert_before_last(self.cfg.T_nozzle)
        self.welds.remap_insert_before_last(n_old)
        self.birth = np.insert(self.birth, n_old - 1, self.t)

    def _refine(self):
        rod = self.rod
        count, j = 0, 0
        lim = self.cfg.max_edge_factor * self.h0
        while j < rod.n - 3:
            # a split must not put the new vertex inside another strand (vertex-segment contact cannot see
            # crossing edge interiors, so the overlap would surface as an inadmissible start of the next step)
            if np.linalg.norm(rod.x[j + 1] - rod.x[j]) > lim and self.sc.can_split(rod.x, j):
                rod.split_edge(j)
                self.thermal.split_edge(j)
                self.welds.remap_split(j)
                self.birth = np.insert(self.birth, j + 1, 0.5 * (self.birth[j] + self.birth[j + 1]))
                count += 1
            else:
                j += 1
        # coarsen: compressed thread (piling at the bed) would otherwise thicken without bound
        i = 1
        lo = self.cfg.min_edge_factor * self.h0
        blocked = list(self.sc.near_contact(rod.x))
        while i < rod.n - 3:
            la = np.linalg.norm(rod.x[i] - rod.x[i - 1])
            lb = np.linalg.norm(rod.x[i + 1] - rod.x[i])
            if blocked[i]:
                i += 1
                continue
            if min(la, lb) < lo:
                del blocked[i]
                dx = rod.x[i - 1] - rod.x[i]  # welds on vertex i move to i - 1 keeping their force
                rod.merge_vertex(i)
                self.thermal.merge_vertex(i)
                self.welds.remap_merge(i, dx)
                self.birth = np.delete(self.birth, i)
                count += 1
            else:
                i += 1
        return count

    # ---------------------------------------------------------------- one step

    def step(self):
        cfg, rod, card, th = self.cfg, self.rod, self.card, self.thermal
        h = cfg.dt
        n_old = rod.n
        dofs, vals, inserted = self.feeder.before_step(h)
        for k in range(rod.n - n_old):
            self._on_insert(n_old + k)
        chi = th.chi
        card.apply(rod, th.T_mean, chi)
        r_v = rod.vertex_radius()
        Ts = th.T_surface
        self.plane.tack_mask = Ts >= card.tack_temperature
        # welds form between strands that are in contact by the barrier's own measure (nominal thickness)
        # and whose interface, at the mean of the two skin temperatures, is at least the weld temperature
        r_contact = np.full(rod.n, cfg.thread_radius)
        self.welds.detect(rod.x, Ts, card.weld_temperature, r_contact, self.dhat)
        if len(self.welds):
            wi, wj = self.welds.i, self.welds.j
            Tp = 0.5 * (Ts[wi] + Ts[wj])  # interface temperature
            cp = 0.5 * (chi[wi] + chi[wj])
            aT = card.shift_factor(Tp)
            mu = card.zero_shear_viscosity * aT * np.exp(card.chi_relax_beta * cp)
            self.welds.grow(h, card.surface_tension, mu)
            # interdiffusion: equivalent time at T_ref while the interface is above the weld temperature,
            # slowed as hard segments order
            self.welds.heal(h, np.where(Tp >= card.weld_temperature, np.clip(1.0 - cp, 0.0, 1.0) / aT, 0.0))
            # placeholder bond modulus: the solid modulus at the pair's solid fraction, floored for the melt
            self.welds.set_stiffness(3.0 * card.G_solid * np.maximum(cp, 0.01))
        if inserted:
            self.sc.set_topology(rod.x, edge_len=self.h0)
        self.static = np.zeros(rod.n, dtype=bool)
        if cfg.active_set:
            protected = np.arange(max(rod.n - 6, 0), rod.n)  # the nozzle end always stays dynamic
            self.static = static_vertices(rod.x, rod.v, chi, protected, cfg.static_chi, cfg.static_speed,
                                          cfg.static_reach_over_radius * cfg.thread_radius)
            if np.any(self.static):
                sd, sv = prescribed_for_static(rod, self.static)
                keep = ~np.isin(sd, dofs)
                dofs = np.concatenate([dofs, sd[keep]])
                vals = np.concatenate([vals, sv[keep]])
        if self.collider is not None:
            self.collider.begin_step(rod.x, axis=self.nozzle.direction(self.t + h))
        info = self.stepper.step(dofs, vals)
        self.feeder.after_step(h)
        self.t += h
        # thermal step on the new geometry
        ell = np.zeros(rod.n)
        el = np.linalg.norm(np.diff(rod.x, axis=0), axis=1)
        ell[:-1] += 0.5 * el
        ell[1:] += 0.5 * el
        rel = np.linalg.norm(rod.v - np.array([0.0, 0.0, 0.0])[None, :], axis=1)
        rel = np.sqrt(rel**2 + cfg.air_speed**2)
        pair = None
        if len(self.welds):
            pair = (self.welds.i, self.welds.j, cfg.h_contact * self.welds.neck_area)
        gap = rod.x[:, 2] - rod.vertex_radius()
        on_bed = np.nonzero(gap < 2 * self.dhat)[0]
        bed = (on_bed, cfg.h_contact * 2 * rod.vertex_radius()[on_bed] * ell[on_bed] * 0.1,
               np.full(on_bed.size, cfg.T_bed)) if on_bed.size else None
        thermal_mod.step(th, rod.x, rod.vertex_radius(), ell, h, rel_speed=rel,
                         fixed=[rod.n - 2, rod.n - 1], pair_conductance=pair, bed_conductance=bed)
        if self._refine():
            self.sc.set_topology(rod.x, edge_len=self.h0)
        return info

    # ---------------------------------------------------------------- running and output

    def pile_clearance(self):
        """Height of the exit above the top of thread laid earlier that lies under the nozzle: thread more than two
        starting stand-offs back along the thread (not the falling extrudate), within the tip radius plus a thread
        diameter of the nozzle axis. inf when there is none."""
        x, r = self.rod.x, self.rod.vertex_radius()
        exit_ = x[-1]
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(x[::-1], axis=0), axis=1))])[::-1]
        d = self.nozzle.direction(self.t)
        rel = x - exit_
        radial = rel - (rel @ d)[:, None] * d[None, :]
        under = (arc > 2.0 * self.H_ref) & (np.linalg.norm(radial, axis=1) <= self.cfg.nozzle_tip_radius + 2.0 * self.cfg.thread_radius)
        if not np.any(under):
            return np.inf
        return float(exit_[2] - np.max(x[under, 2] + r[under]))

    def pile_stop(self):
        """The reason to stop when the pile under the nozzle leaves less than (1 - max_pile_fraction) of the starting
        stand-off, else None."""
        f = self.cfg.max_pile_fraction
        if f is None:
            return None
        c = self.pile_clearance()
        if c < (1.0 - f) * self.H_ref:
            return (f"the pile under the nozzle is {c * 1e3:.2f} mm below the exit, less than "
                    f"{(1.0 - f):.0%} of the {self.H_ref * 1e3:.2f} mm stand-off")
        return None

    def run(self, duration):
        cfg = self.cfg
        n_steps = int(round(duration / cfg.dt))
        every = max(1, int(round(cfg.save_every / cfg.dt)))
        t0 = time.perf_counter()
        for k in range(1, n_steps + 1):
            info = self.step()
            if k % every == 0:
                self.frames.append(self._frame())
            if k % 10 == 0:
                reason = self.pile_stop()
                if reason is not None:
                    self.stopped = dict(t=self.t, reason=reason)
                    if self.verbose:
                        print(f"t={self.t * 1e3:8.1f} ms: {reason}; stopping", flush=True)
                    if k % every != 0:
                        self.frames.append(self._frame())
                    break
            if self.verbose and k % max(1, n_steps // 20) == 0:
                its = np.mean([h_.iterations for h_ in self.stepper.history[-200:]])
                print(f"t={self.t * 1e3:8.1f} ms  n={self.rod.n:6d}  welds={len(self.welds):5d}  newton={its:4.1f}  "
                      f"contacts={info.contacts:5d}  steps/s={k / (time.perf_counter() - t0):6.1f}  "
                      f"T_tip={self.thermal.T_mean[0] - 273.15:6.1f} C", flush=True)
            if self.out and (time.perf_counter() - self._last_ckpt) > 60 * cfg.checkpoint_minutes:
                self.checkpoint()
        return self.summary(time.perf_counter() - t0)

    def _frame(self):
        """One history frame: everything the viewer colours by, per vertex (vertices are renumbered by remeshing,
        so each frame carries its own copy rather than an index into the final state)."""
        f32 = np.float32
        return dict(t=self.t, x=self.rod.x.astype(f32), T=self.thermal.T_mean.astype(f32),
                    chi=self.thermal.chi.astype(f32), birth=self.birth.astype(f32),
                    radius=self.rod.vertex_radius().astype(f32),
                    speed=np.linalg.norm(self.rod.v, axis=1).astype(f32),
                    weld_i=np.asarray(self.welds.i, dtype=np.int32), weld_j=np.asarray(self.welds.j, dtype=np.int32))

    def summary(self, wall):
        hist = self.stepper.history
        return dict(sim_time=self.t, wall_seconds=wall, vertices=self.rod.n, welds=len(self.welds),
                    newton_mean=float(np.mean([h_.iterations for h_ in hist])) if hist else 0.0,
                    unconverged=int(sum(not h_.converged for h_ in hist)),
                    soft_prescribed_steps=int(sum(h_.soft_prescribed for h_ in hist)),
                    prescribed_residual_max=float(max((h_.prescribed_residual for h_ in hist), default=0.0)),
                    tolerated_overlaps_max=int(max((h_.tolerated_overlaps for h_ in hist), default=0)),
                    stopped=self.stopped,
                    steps_with_tolerated_overlaps=int(sum(h_.tolerated_overlaps > 0 for h_ in hist)),
                    material_status=self.card.status)

    def manifest(self):
        return dict(vtp2_version=__import__("vtp2").__version__, config=asdict(self.cfg),
                    material=dict(path=self.cfg.material, name=self.card.name, status=self.card.status),
                    nozzle=repr(self.nozzle), seed=self.cfg.seed)

    def save(self, path=None):
        path = Path(path) if path else self.out
        if path is None:
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(path, "w") as f:
            f.attrs["manifest"] = json.dumps(self.manifest(), default=str)
            g = f.create_group("final")
            g.attrs["t"] = self.t
            g["x"] = self.rod.x
            g["radius"] = self.rod.radius
            g["T"] = self.thermal.T_mean
            g["chi"] = self.thermal.chi
            g["birth"] = self.birth
            g["weld_i"], g["weld_j"] = self.welds.i, self.welds.j
            g["weld_neck_radius"] = self.welds.neck_radius
            g["weld_healing"] = self.welds.healing
            g["weld_capacity"] = self.welds.capacity
            hist = f.create_group("history")
            for k, fr in enumerate(self.frames):
                s = hist.create_group(f"{k:06d}")
                s.attrs["t"] = fr["t"]
                for name, data in fr.items():
                    if name != "t":
                        s.create_dataset(name, data=data, compression="gzip", shuffle=True)

    def export_viewer(self, path=None):
        """The saved run as an interactive page (vtp2.viewer); call after save()."""
        from .viewer import load_run, write_html
        if self.out is None:
            return None
        return write_html([load_run(self.out)], Path(path) if path else self.out.with_suffix(".html"))

    def export_vtk(self, path=None):
        """Final thread as a VTK polyline with temperature, solid fraction, deposition time and radius."""
        from .vtk import write_polyline
        path = Path(path) if path else (self.out.with_suffix(".vtk") if self.out else None)
        if path is None:
            return None
        write_polyline(path, self.rod.x, dict(T_C=self.thermal.T_mean - 273.15, chi=self.thermal.chi,
                                              birth_s=self.birth, radius_mm=1e3 * self.rod.vertex_radius()))
        return path

    def checkpoint(self):
        if self.out is None:
            return
        ck = self.out.with_suffix(".ckpt.pkl")
        state = dict(t=self.t, rod=self.rod.__dict__, thermal=self.thermal, welds=self.welds.__dict__,
                     feeder=dict(s=self.feeder.s, t=self.feeder.t), birth=self.birth,
                     plane_lam=self.plane.lam)
        tmp = ck.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump(state, fh)
        tmp.replace(ck)
        self._last_ckpt = time.perf_counter()
