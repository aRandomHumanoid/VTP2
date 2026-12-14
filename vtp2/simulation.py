"""VTP simulation driver: one coupled step = insertion, material update, tack and welds, mechanics, heat.

Order within a step (staggered coupling, one pass):
  1. material enters at the nozzle (insertion keeps every per-vertex array in step);
  2. relaxation times and the solid-mode modulus follow temperature and solid fraction (material card);
  3. hot thread touching the bed anchors where it lands (no slip; cohesive capacity from the wetted contact strip,
     damage updated after each solve); welds form between touching strands whose interface (the mean of the two
     skins) is hot enough, hold from first contact, and grow necks and heal;
  4. the implicit mechanical step (Newton, intersection-free line search);
  5. the thermal step on the new geometry: over a heated bed (thermal_bc "printer", reports/Thread bed cooling on
     PEI steel.md) each vertex convects and radiates from its exposed perimeter to the warm air and radiant
     surroundings at its height, thread lying on the bed conducts to the bed surface, touching threads conduct to
     each other, and nearby thread takes over part of the air and radiant exchange;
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
from .contact import BedBonds, NozzleCollider, PlaneContact, TubeContact as SelfContact
from .contact.bed_bonds import DRAW, jkr_half_width
from .material import MaterialCard
from .nozzle import NozzleFeeder
from .solver import Stepper
from .active_set import prescribed_for_static, static_vertices
from .welding import Welds
from .contact.barrier import barrier_d1


def _stretch_rates(x, v):
    """Per vertex, the larger magnitude of the axial stretch rates (1/s) of its adjoining edges."""
    e = np.diff(x, axis=0)
    L2 = np.maximum(np.sum(e * e, axis=1), 1e-300)
    rate = np.abs(np.sum(np.diff(v, axis=0) * e, axis=1)) / L2
    out = np.zeros(x.shape[0])
    out[:-1] = rate
    out[1:] = np.maximum(out[1:], rate)
    return out


def _voronoi_lengths(x):
    """Each vertex's share of thread length: half of each adjoining edge."""
    el = np.linalg.norm(np.diff(x, axis=0), axis=1)
    ell = np.zeros(x.shape[0])
    ell[:-1] += 0.5 * el
    ell[1:] += 0.5 * el
    return ell


@dataclass
class VTPConfig:
    material: str
    thread_radius: float = 2.5e-4      # m, radius after die swell
    h0_over_radius: float = 0.2        # inserted edge length / radius (0.05 mm at r = 0.25 mm)
    max_edge_factor: float = 2.0
    min_edge_factor: float = 0.4
    dt: float = 8e-4                   # s (two steps per inserted vertex at 30 mm/s)
    T_nozzle: float = 483.15           # K
    T_bed: float = 333.15              # K, bed set point (60 C)
    T_air: float = 298.15              # K, room air and walls
    air_speed: float = 0.0             # m/s (part-cooling fan)
    thermal_bc: str = "printer"        # "printer": heated, coated steel bed with its warm air and radiant view
                                       # (reports/Thread bed cooling on PEI steel.md); "legacy": room air and walls
                                       # everywhere, bed term h_contact 2 r l / 10 toward T_bed, welds conduct
                                       # through their necks
    bed_coating_thickness: float = 1.5e-4  # m, polymer over the steel: 0.15 mm PEI film; 7.5e-5 powder-coated
                                           # (textured) PEI; 0 bare steel
    bed_coating_conductivity: float = 0.22  # W/m/K, PEI
    bed_surface_drop: float = 0.15     # bed surface T_set - f (T_set - T_room): 55 C at a 60 C set point
    bed_air_fraction: float = 0.85     # air at the bed surface T_room + f (T_set - T_room), decaying with height
    bed_air_decay_height: float | None = None  # m; None: 9.4 mm ((T_set - T_room) / 41 K)^(-1/4)
    bed_emissivity: float = 0.9
    strand_conductance: float | None = None  # W/m/K between touching threads; None: two constrictions in series
                                             # (about 0.2)
    thermal_halo: bool = True          # nearby thread takes over part of the air and radiant exchange
    halo_radius: float = 3e-3          # m, the still-air film a 0.5 mm thread convects through
    halo_every: float = 0.01           # s between halo updates
    halo_convection_factor: float = 3.0  # convective share 1 - exp(-c S) against the radiant 1 - exp(-S) (S: summed
                                         # view factor): a parallel neighbour 0.5-2 mm away shields 2.5-4 times more
                                         # of the conduction film than of the view
    h_air_factor: float = 1.0          # factor on the convection coefficient (sensitivity: a measured free-strand
                                       # 20-40 W/m^2/K against the correlations' 55-68)
    mu_bed: float = 0.5
    dhat_over_radius: float = 0.02
    newton_tol: float = 1e-3
    shells: int = 1
    h_contact: float = 2000.0          # W/m^2/K, weld and bed contact conductance (placeholder; legacy thermal_bc)
    weld_attach_stiffness: float | None = None  # N/m a weld has from first contact; None: carry the weight
                                                # of 20 radii of thread within half the barrier range
    pile_stop_diameters: float | None = 1.0  # stop when thread laid earlier lies under the nozzle face within this
                                             # many thread diameters of the exit: the extrudate has no room left to
                                             # leave and the nozzle buries itself in its pile; None disables the stop
    pile_stop_time: float = 0.1        # s, and has stayed there this long: a moving nozzle passes over folds and
                                       # leaves them behind, a buried one stays buried
    nozzle_collider: bool = True       # the nozzle tip (flat face and cone) keeps deposited thread out
    nozzle_tip_radius: float = 5e-4    # m, flat face at the exit (placeholder: about 1 mm across for a 0.4 mm nozzle)
    nozzle_cone_half_angle_deg: float = 45.0  # cone half-angle from the axis (placeholder; measure the nozzle)
    nozzle_body_radius: float = 3e-3   # m, where the cone meets the nozzle body
    nozzle_dhat_over_radius: float = 0.08     # nozzle barrier range / thread radius
    nozzle_exempt_over_radius: float = 2.8    # extrudate within this arc length of the exit is exempt; straight
                                              # extrudate must clear the stub (stub + 2 r + dhat)
    k_adh: float = 0.0                 # tack well stiffness (N/m); 0 disables tack (bed anchors replace it)
    d_adh_over_radius: float = 0.05
    bed_adhesion: bool = True          # hot thread anchors to the bed where it lands (cohesive anchors); False for a
                                       # non-stick bed (glue stick, PTFE, UHMW-PE), which keeps plain friction
    bed_roughness: float = 3e-7        # m, roughness the melt fills to wet the bed: 0.3 um smooth PEI or glass,
                                       # about 20 um textured (powder-coated) PEI
    bed_grow_width: bool = False       # grow each anchor's contact width by Hopper spreading (else the card's width)
    bed_molten: str = "mode"           # how a molten contact gives way when pulled: "mode" peels or draws a string,
                                       # whichever needs less stress (reports/TPU melt relaxation and green
                                       # strength.md); "peel" always peels (W, card strength); "hold" never fails
                                       # until the skin freezes
    bed_g0: float | None = None        # J/m^2, fresh-contact adhesion energy G0; None: the card's best guess.
                                       # Unmeasured and the deciding number
    weld_failure: bool = True          # hot welds peel or draw by the same stress rule; False: welds are permanent
    bed_dissipation_factor: float = 1.0  # k_phi in Gamma = G0 (1 + k_phi tan delta)
    bed_rate_factor: float = 1.0       # k_omega, contact frequency over the thread's stretch rate
    bed_string_strain: float = 3.0     # Hencky strain at which a drawn string lets go (about 0.3 mm)
    save_every: float = 0.01           # s, decimated history (100 Hz)
    checkpoint_minutes: float = 15.0
    active_set: bool = True
    static_chi: float = 0.95           # solid fraction above which thread may turn static
    static_speed: float = 1e-4         # m/s
    static_reach_over_radius: float = 8.0  # keep thread within this distance of moving material dynamic
    static_settled: bool = True        # also freeze settled laid thread: held by an intact bed anchor, skin below the
                                       # bed freeze temperature, slow for static_settle_time (a slowly solidifying melt
                                       # never reaches static_chi within a print)
    static_settle_time: float = 0.05   # s, how long a vertex must have been at rest before it may freeze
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
        if cfg.thermal_bc not in ("printer", "legacy"):
            raise ValueError(f"thermal_bc must be 'printer' or 'legacy', not {cfg.thermal_bc!r}")
        self.dhat = cfg.dhat_over_radius * r0
        # barrier sized to carry the weight of 20 radii of thread per contact pair at half its range
        weight = self.card.density * 9.81 * math.pi * r0**2 * 20 * r0
        # a new weld holds that load within half the barrier range: hot contacts attach before necks grow
        k_attach = cfg.weld_attach_stiffness if cfg.weld_attach_stiffness is not None else weight / (0.5 * self.dhat)
        self.welds = Welds(exclude=int(math.ceil(math.pi * r0 / self.h0)) + 2, k_attach=k_attach,
                           t_full=self.card.weld_full_heal_time, strength=self.card.weld_strength)
        if cfg.weld_failure:
            # a fresh TPU-TPU interface costs the work of cohesion 2 gamma, a healed molten neck about
            # weld_healed_energy; the instant contact is at least as wide as the bed's (rubber JKR) strip
            self.welds.set_failure(W_coh=2.0 * self.card.surface_tension, G_heal=self.card.weld_healed_energy,
                                   k_phi=cfg.bed_dissipation_factor, k_omega=cfg.bed_rate_factor,
                                   eps_s=cfg.bed_string_strain, a_floor=0.5 * self.card.bed_contact_width)
        self.sc = SelfContact(thickness=2 * r0, dhat=self.dhat, kappa=1.0)
        kappa = self.sc.kappa_for_load(weight)
        self.sc.kappa = kappa
        self.sc.set_topology(self.rod.x, edge_len=self.h0)
        # the bed carries the thread's viscous loads (tens of mN when anchored thread is compressed), not only its
        # weight (uN): size its barrier so that its stiffness at a tenth of its range, kappa b''(0.1 dhat) with
        # b''(0.1 dhat) = 121.6, matches the thread's own viscous axial stiffness over one edge and one step,
        # 3 eta A / (h0 dt); a barrier sized for the weight alone closes to picometre gaps under such loads and
        # stalls Newton
        k_visc = 3.0 * self.card.zero_shear_viscosity * math.pi * r0**2 / (self.h0 * cfg.dt)
        self.plane = PlaneContact(z0=0.0, dhat=self.dhat, kappa=max(weight / self.dhat, k_visc / 121.6),
                                  mu=cfg.mu_bed, eps_v=1e-3)
        self.plane.k_adh = cfg.k_adh
        self.plane.d_adh = cfg.d_adh_over_radius * r0
        self.env = None  # what the thread exchanges heat with, over a heated bed
        if cfg.thermal_bc == "printer":
            self.env = thermal_mod.PrinterBed(
                T_set=cfg.T_bed, T_room=cfg.T_air, surface_drop=cfg.bed_surface_drop, air_fraction=cfg.bed_air_fraction,
                decay_height=cfg.bed_air_decay_height, emissivity=cfg.bed_emissivity,
                coat_thickness=cfg.bed_coating_thickness, coat_conductivity=cfg.bed_coating_conductivity,
                z0=self.plane.z0)
        # the bed temperature thread on it approaches: the surface over a heated bed, else the set point
        self.T_bed_sink = self.env.T_surface if self.env is not None else cfg.T_bed
        self.halo_S = np.zeros(self.rod.n)            # summed view factor to nearby thread, per vertex
        self.halo_T = np.full(self.rod.n, cfg.T_nozzle)  # K, its view-weighted surface temperature
        self._halo_t = -math.inf
        extras = [self.welds]
        self.bed = None
        if cfg.bed_adhesion:
            card = self.card
            G0 = cfg.bed_g0 if cfg.bed_g0 is not None else card.bed_fresh_adhesion_energy
            self.bed = BedBonds(z0=self.plane.z0, sigma=card.bed_strength, W=G0,
                                G_mature=card.bed_peel_energy, roughness=cfg.bed_roughness,
                                width=card.bed_contact_width, grow_width=cfg.bed_grow_width, molten=cfg.bed_molten,
                                k_phi=cfg.bed_dissipation_factor, k_omega=cfg.bed_rate_factor,
                                eps_s=cfg.bed_string_strain)
            # anchor stiffness: the thread's own viscous axial stiffness over one edge and one step, 3 eta A / (h0 dt),
            # as M1's ties use (numerical conditioning; the cohesive law, not k, sets strength and toughness)
            self._anchor_k_per_eta = 3.0 * math.pi * r0**2 / (self.h0 * cfg.dt)
            self._jkr = jkr_half_width(card.bed_work_of_adhesion, r0, card.plane_strain_modulus)
            extras.append(self.bed)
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
        self._pile_since = None  # when the pile under the face last came within the stop distance
        self.birth = np.zeros(self.rod.n)
        self.rest_time = np.zeros(self.rod.n)  # s each vertex has been at rest (below static_speed)
        self.static = np.zeros(self.rod.n, dtype=bool)
        self.frames = []
        self._last_ckpt = time.perf_counter()

    # ---------------------------------------------------------------- per-vertex array maintenance

    def _on_insert(self, n_old):
        self.thermal.insert_before_last(self.cfg.T_nozzle)
        self.welds.remap_insert_before_last(n_old)
        if self.bed is not None:
            self.bed.remap_insert_before_last(n_old)
        self.birth = np.insert(self.birth, n_old - 1, self.t)
        self.rest_time = np.insert(self.rest_time, n_old - 1, 0.0)
        k = max(n_old - 2, 0)  # the new vertex sits beside the last free one: it shares its surroundings
        self.halo_S = np.insert(self.halo_S, n_old - 1, self.halo_S[k])
        self.halo_T = np.insert(self.halo_T, n_old - 1, self.halo_T[k])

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
                if self.bed is not None:
                    self.bed.remap_split(j)
                self.birth = np.insert(self.birth, j + 1, 0.5 * (self.birth[j] + self.birth[j + 1]))
                self.rest_time = np.insert(self.rest_time, j + 1, 0.0)  # a new vertex starts unsettled
                self.halo_S = np.insert(self.halo_S, j + 1, 0.5 * (self.halo_S[j] + self.halo_S[j + 1]))
                self.halo_T = np.insert(self.halo_T, j + 1, 0.5 * (self.halo_T[j] + self.halo_T[j + 1]))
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
                if self.bed is not None:
                    self.bed.remap_merge(i)
                self.birth = np.delete(self.birth, i)
                self.rest_time = np.delete(self.rest_time, i)
                self.halo_S = np.delete(self.halo_S, i)
                self.halo_T = np.delete(self.halo_T, i)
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
            # placeholder bond modulus: the room-temperature solid modulus at the pair's solid fraction, floored for
            # the melt (not the temperature-faded solid mode of the rod, which would leave a hot weld only k_attach)
            self.welds.set_stiffness(3.0 * card.G_solid * np.maximum(cp, 0.01))
        bed = self.bed
        if bed is not None:
            # hot thread touching the bed anchors where it is; anchors wet the bed and (optionally) spread
            eta_v = card.viscosity(Ts, chi)
            eligible = np.ones(rod.n, dtype=bool)
            eligible[-2:] = False  # the clamped nozzle end
            # bed contact by the barrier's own measure (the nominal contact radius, as for welds)
            bed.detect(rod.x, r_contact, Ts, card.tack_temperature, self.dhat, self._anchor_k_per_eta * eta_v,
                       eligible=eligible)
            bed.wet(h, rod.x, r_contact, self.dhat, Ts, eta_v, card.surface_tension, card.bed_freeze_temperature)
            if bed.grow_width:
                ell_v = _voronoi_lengths(rod.x)
                f_n = -self.plane.kappa * barrier_d1(self.plane.distances(rod.x, r_contact), self.plane.dhat) / ell_v
                bed.spread(h, cfg.thread_radius, card.surface_tension, eta_v, f_n, Ts,
                           100.0 * card.zero_shear_viscosity, self._jkr)
        if inserted:
            self.sc.set_topology(rod.x, edge_len=self.h0)
        self.static = np.zeros(rod.n, dtype=bool)
        if cfg.active_set:
            protected = np.arange(max(rod.n - 6, 0), rod.n)  # the nozzle end always stays dynamic
            settled = movers = None
            if cfg.static_settled and bed is not None and len(bed):
                # conservative: on an intact bed anchor (undamaged, no string beyond numerical noise of 1 um), skin
                # cooled below the freeze temperature (its contact can no longer peel or draw), and at rest for
                # static_settle_time; thread that is moving or still hot keeps everything within reach dynamic
                settled = np.zeros(rod.n, dtype=bool)
                intact = (bed.D == 0.0) & (bed.S <= 0.004 * cfg.thread_radius) & (bed.mode != DRAW)
                settled[bed.a[intact]] = True
                cold = Ts < card.bed_freeze_temperature
                settled &= cold & (self.rest_time >= cfg.static_settle_time)
                movers = (np.linalg.norm(rod.v, axis=1) > cfg.static_speed) | ~cold
            self.static = static_vertices(rod.x, rod.v, chi, protected, cfg.static_chi, cfg.static_speed,
                                          cfg.static_reach_over_radius * cfg.thread_radius, settled=settled,
                                          movers=movers)
            if np.any(self.static):
                sd, sv = prescribed_for_static(rod, self.static)
                keep = ~np.isin(sd, dofs)
                dofs = np.concatenate([dofs, sd[keep]])
                vals = np.concatenate([vals, sv[keep]])
        self._static_stats = getattr(self, "_static_stats", [0, 0.0, 0])
        ns = int(np.count_nonzero(self.static))
        self._static_stats = [max(self._static_stats[0], ns), self._static_stats[1] + ns / max(rod.n, 1),
                              self._static_stats[2] + 1]
        if self.collider is not None:
            self.collider.begin_step(rod.x, axis=self.nozzle.direction(self.t + h))
        info = self.stepper.step(dofs, vals)
        # failure of bed anchors and hot welds from the converged state (lagged: it takes effect in the next
        # solve); the pull rate at a vertex is the larger axial stretch rate of its two edges
        rate = _stretch_rates(rod.x, rod.v)
        at_rest = np.linalg.norm(rod.v, axis=1) <= cfg.static_speed
        self.rest_time = np.where(at_rest, self.rest_time + h, 0.0)
        if bed is not None:
            bed.update_damage(rod.x, _voronoi_lengths(rod.x), Ts, card.bed_freeze_temperature, self.T_bed_sink,
                              rate=rate, moduli=card.melt_moduli)
        self.welds.update_failure(rod.x, Ts, card.weld_temperature, rate, card.melt_moduli)
        self.feeder.after_step(h)
        self.t += h
        self._thermal_step(h)  # on the new geometry
        if self._refine():
            self.sc.set_topology(rod.x, edge_len=self.h0)
        return info

    def _thermal_step(self, h):
        cfg, rod, th, card = self.cfg, self.rod, self.thermal, self.card
        ell = _voronoi_lengths(rod.x)
        r_v = rod.vertex_radius()
        rel = np.sqrt(np.sum(rod.v**2, axis=1) + cfg.air_speed**2)
        fixed = [rod.n - 2, rod.n - 1]
        if self.env is None:  # legacy: room air and walls everywhere, a weak bed term, welds conduct through necks
            pair = None
            if len(self.welds):
                pair = (self.welds.i, self.welds.j, cfg.h_contact * self.welds.neck_area)
            gap = rod.x[:, 2] - r_v
            on_bed = np.nonzero(gap < 2 * self.dhat)[0]
            bed = (on_bed, cfg.h_contact * 2 * r_v[on_bed] * ell[on_bed] * 0.1,
                   np.full(on_bed.size, cfg.T_bed)) if on_bed.size else None
            thermal_mod.step(th, rod.x, r_v, ell, h, rel_speed=rel, fixed=fixed, pair_conductance=pair,
                             bed_conductance=bed, h_scale=cfg.h_air_factor)
            return
        env = self.env
        Ts = th.T_surface
        r0 = cfg.thread_radius
        z = rod.x[:, 2]
        # contact by the barrier's own measure (nominal thickness), with the thermal margin of two barrier ranges
        on_bed = z - self.plane.z0 - r0 < 2.0 * self.dhat
        touch = 2.0 * r0 + 2.0 * self.dhat
        ci, cj, passages = thermal_mod.strand_contacts(rod.x, touch, self.welds.exclude)
        # thread on the bed convects and radiates from its upper half (G'_bed counts the air below its centre); each
        # thread it touches hides the quarter of its perimeter facing it
        exposed = np.clip(1.0 - 0.5 * on_bed - 0.25 * passages, 0.0, 1.0)
        T_a = env.air_temperature(z)
        T_rad = env.radiant_temperature(np.where(on_bed, env.VIEW_LYING, env.VIEW_FREE))
        if cfg.thermal_halo:
            if self.t - self._halo_t >= cfg.halo_every - 1e-12 or self.halo_S.size != rod.n:
                self.halo_S, self.halo_T = thermal_mod.neighbour_halo(rod.x, r_v, ell, Ts, cfg.halo_radius,
                                                                      self.welds.exclude, touch)
                self._halo_t = self.t
            f_rad = 1.0 - np.exp(-self.halo_S)
            f_conv = 1.0 - np.exp(-cfg.halo_convection_factor * self.halo_S)
            T_a = (1.0 - f_conv) * T_a + f_conv * self.halo_T
            T_rad = ((1.0 - f_rad) * T_rad**4 + f_rad * self.halo_T**4) ** 0.25
        bed = None
        bi = np.nonzero(on_bed)[0]
        if bi.size:
            k_air = thermal_mod.air_conductivity(0.5 * (Ts[bi] + env.T_surface))
            G = thermal_mod.bed_line_conductance(r_v[bi], card.k, k_air, env.coat_thickness, env.coat_conductivity)
            bed = (bi, G * ell[bi], np.full(bi.size, env.T_surface))
        pair = None
        if ci.size:
            if cfg.strand_conductance is not None:
                g = np.full(ci.size, cfg.strand_conductance)
            else:
                g = thermal_mod.strand_line_conductance(0.5 * (r_v[ci] + r_v[cj]), card.k,
                                                        thermal_mod.air_conductivity(0.5 * (Ts[ci] + Ts[cj])))
            # each vertex links to the nearest vertex of each passage it touches with half its share of length; the
            # partner's own link back supplies the other half, so a side-by-side contact conducts g per metre
            pair = (ci, cj, 0.5 * g * ell[ci])
        thermal_mod.step(th, rod.x, r_v, ell, h, rel_speed=rel, fixed=fixed, pair_conductance=pair,
                         bed_conductance=bed, exposed=exposed, T_air=T_a, T_rad=T_rad, h_scale=cfg.h_air_factor)

    # ---------------------------------------------------------------- running and output

    def pile_clearance(self):
        """Height of the exit above the top of thread laid earlier that lies under the nozzle face: thread more than
        two starting stand-offs back along the thread (not the falling extrudate) whose centreline is within the
        face radius of the nozzle axis. Thread beside the face, under the cone, does not block the exit and can sit
        higher than it, so it does not count. Thickness is the contact radius the nozzle barrier uses, not the
        radius compressed thread swells to. inf when there is none."""
        x, r = self.rod.x, np.full(self.rod.n, self.cfg.thread_radius)
        exit_ = x[-1]
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(x[::-1], axis=0), axis=1))])[::-1]
        d = self.nozzle.direction(self.t)
        rel = x - exit_
        radial = rel - (rel @ d)[:, None] * d[None, :]
        under = (arc > 2.0 * self.H_ref) & (np.linalg.norm(radial, axis=1) <= self.cfg.nozzle_tip_radius)
        if not np.any(under):
            return np.inf
        return float(exit_[2] - np.max(x[under, 2] + r[under]))

    def pile_stop(self):
        """The reason to stop when thread laid earlier has lain under the nozzle face within pile_stop_diameters
        thread diameters of the exit for at least pile_stop_time, else None."""
        n = self.cfg.pile_stop_diameters
        if n is None:
            return None
        c = self.pile_clearance()
        D = 2.0 * self.cfg.thread_radius
        if not c < n * D:
            self._pile_since = None
            return None
        if self._pile_since is None:
            self._pile_since = self.t
        if self.t - self._pile_since >= self.cfg.pile_stop_time - 1e-12:
            return (f"the pile under the nozzle face has stayed within {n:g} thread diameter{'s' if n != 1 else ''} "
                    f"({n * D * 1e3:.2f} mm) of the exit for {(self.t - self._pile_since) * 1e3:.0f} ms; "
                    f"now {c * 1e3:.2f} mm below it")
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
                    weld_i=np.asarray(self.welds.i, dtype=np.int32), weld_j=np.asarray(self.welds.j, dtype=np.int32),
                    bed_i=np.asarray(self.bed.a if self.bed is not None else [], dtype=np.int32))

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
                    bed_anchors=len(self.bed) if self.bed is not None else 0,
                    bed_anchors_formed=self.bed.formed if self.bed is not None else 0,
                    bed_anchors_broken=self.bed.broken if self.bed is not None else 0,
                    bed_anchors_broken_molten=self.bed.broken_molten if self.bed is not None else 0,
                    bed_anchors_drawn_off=self.bed.drawn_off if self.bed is not None else 0,
                    welds_peeled=self.welds.peeled, welds_drawn_off=self.welds.drawn_off,
                    static_vertices_final=int(np.count_nonzero(self.static)),
                    static_vertices_peak=getattr(self, "_static_stats", [0, 0.0, 1])[0],
                    static_fraction_mean=(getattr(self, "_static_stats", [0, 0.0, 1])[1]
                                          / max(getattr(self, "_static_stats", [0, 0.0, 1])[2], 1)),
                    bed_peak_peel_use=self.bed.peak_peel_use if self.bed is not None else 0.0,
                    bed_peak_shear_use=self.bed.peak_shear_use if self.bed is not None else 0.0,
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
            if self.bed is not None:
                g["bed_i"] = self.bed.a
                g["bed_damage"] = self.bed.D
                g["bed_wetting"] = self.bed.w
                g["bed_contact_width"] = self.bed.contact_width()
                g["bed_mode"] = self.bed.mode
                g["bed_string"] = self.bed.S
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
                     plane_lam=self.plane.lam, bed=None if self.bed is None else self.bed.__dict__)
        tmp = ck.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump(state, fh)
        tmp.replace(ck)
        self._last_ckpt = time.perf_counter()
