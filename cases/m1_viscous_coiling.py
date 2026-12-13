"""M1 case: steady coiling of a Newtonian viscous thread falling onto a plate, and the sewing machine.

The thread is Discrete-Viscous-Threads physics: one fast Maxwell mode with E * lambda = 3 mu (Trouton
stretching 3 mu A, bending 3 mu I, twisting mu J), material inserted at the nozzle, refinement of
stretched edges. The coiling frequency is the rotation rate of the thread's crossing of a fixed height
just above the plate.

Usage:
    python cases/m1_viscous_coiling.py --height 0.03 --time 6
    python cases/m1_viscous_coiling.py --heights 0.01,0.02,0.04,0.08 --time 8
    python cases/m1_viscous_coiling.py --height 0.03 --belt 0.01      # fluid-mechanical sewing machine
"""
from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import h5py
import numpy as np

import vtp2  # noqa: F401
from vtp2.contact import PlaneContact, TubeContact as SelfContact
from vtp2.contact.stiffness import initial_kappa
from vtp2.nozzle import AnalyticNozzle, NozzleFeeder
from vtp2.solver import Stepper
from vtp2.viewer import load_run, write_html


@dataclass
class ViscousParams:
    nu: float = 0.03              # kinematic viscosity, m^2/s
    density: float = 970.0        # kg/m^3
    nozzle_radius: float = 1e-3   # m (thread radius at the nozzle)
    exit_speed: float = 0.02      # m/s
    height: float = 0.03          # nozzle above plate, m
    belt_speed: float = 0.0       # m/s (0 = steady coiling on a plate)
    mu_plate: float = 0.5
    h0_over_radius: float = 0.5   # inserted edge length / nozzle radius
    max_edge_factor: float = 2.0  # refine edges longer than this * h0
    min_edge_factor: float = 0.4  # merge edges shorter than this * h0
    dt: float = 2e-3
    sim_time: float = 6.0
    newton_tol: float = 1e-3
    probe_height_radii: float = 3.0  # frequency probe height above the plate, in nozzle radii
    max_pile_fraction: float = 0.33  # stop when the coil pile reaches this fraction of the nozzle height
    save_every: float = 0.02         # s, frames kept for the viewer
    seed: int = 0

    @property
    def mu(self):
        return self.nu * self.density


def build(p: ViscousParams):
    r0 = p.nozzle_radius
    h0 = p.h0_over_radius * r0
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, p.height), axis=(0, 0, -1), speed=p.exit_speed)
    lam = 1e-6 * p.dt  # a "fast" mode: viscous limit
    E = 3.0 * p.mu / lam
    rod = NozzleFeeder.initial_rod(nozzle, h0, 6, radius=r0, density=p.density, E=[E], G=[E / 3.0],
                                   relax=[lam], conserve_volume=True)
    feeder = NozzleFeeder(rod, nozzle, h0)
    rod.contact_radius = r0
    rng = np.random.default_rng(p.seed)
    rod.x[:-2, :2] += 1e-3 * r0 * rng.standard_normal((rod.n - 2, 2))
    dhat = 0.02 * r0
    sc = SelfContact(thickness=2 * r0, dhat=dhat, kappa=1.0)
    # barrier sized to carry the weight of 20 nozzle radii of thread per contact pair at half its range
    weight = p.density * 9.81 * math.pi * r0**2 * 20 * r0
    kappa = max(initial_kappa(rod, dhat, 2 * r0)[0], sc.kappa_for_load(weight))
    sc.kappa = kappa
    sc.set_topology(rod.x, edge_len=h0)
    plane = PlaneContact(z0=0.0, dhat=dhat, kappa=weight / dhat, mu=p.mu_plate, velocity=(p.belt_speed, 0.0),
                         eps_v=1e-2 * p.exit_speed)
    st = Stepper(rod, h=p.dt, self_contact=sc, plane=plane, tol_x=p.newton_tol * h0)
    return rod, feeder, st, sc, h0


def probe_azimuth(x, z_probe):
    """Azimuth (about the nozzle axis) of the lowest crossing of height z_probe by the thread in flight,
    walking from the nozzle down."""
    z = x[:, 2]
    for i in range(len(z) - 1, 0, -1):  # from the nozzle end toward the tip
        if (z[i] - z_probe) * (z[i - 1] - z_probe) <= 0 and z[i] != z[i - 1]:
            f = (z[i] - z_probe) / (z[i] - z[i - 1])
            pt = x[i] + f * (x[i - 1] - x[i])
            return math.atan2(pt[1], pt[0]), math.hypot(pt[0], pt[1])
    return None, None


def run(p: ViscousParams, out: Path | None = None, verbose=True):
    rod, feeder, st, sc, h0 = build(p)
    n_steps = int(round(p.sim_time / p.dt))
    z_probe = p.probe_height_radii * p.nozzle_radius
    az_t, az = [], []
    frames, times = [], []
    every = max(1, int(round(p.save_every / p.dt)))
    t0 = time.perf_counter()
    for k in range(1, n_steps + 1):
        t = k * p.dt
        dofs, vals, inserted = feeder.before_step(p.dt)
        if inserted:
            sc.set_topology(rod.x, edge_len=h0)
        info = st.step(dofs, vals)
        feeder.after_step(p.dt)
        refined = rod.refine(p.max_edge_factor * h0, keep_last=2, can_split=sc.can_split)
        refined += rod.coarsen(p.min_edge_factor * h0, keep_last=2, blocked=sc.near_contact(rod.x))
        if refined:
            sc.set_topology(rod.x, edge_len=h0)
        if k % 50 == 0 and pile_height(rod.x, p.height) > p.max_pile_fraction * p.height:
            if verbose:
                print(f"t={t:6.2f} s: the coil pile reached {p.max_pile_fraction:.0%} of the nozzle height; stopping "
                      "(no nozzle collider yet)", flush=True)
            break
        if k % every == 0:
            frames.append(rod.x.astype(np.float32))
            times.append(t)
        a, rad = probe_azimuth(rod.x, z_probe)
        if a is not None:
            az_t.append(t)
            az.append(a)
        if verbose and k % 250 == 0:
            its = np.mean([h.iterations for h in st.history[-250:]])
            print(f"t={t:6.2f} s  n={rod.n}  steps/s={k / (time.perf_counter() - t0):6.1f}  newton={its:4.1f}  "
                  f"contacts={info.contacts}", flush=True)
    freq = coiling_frequency(np.array(az_t), np.array(az), t_skip=0.4 * (az_t[-1] if az_t else p.sim_time))
    stats = dict(wall_seconds=time.perf_counter() - t0, steps=n_steps,
                 newton_mean=float(np.mean([h.iterations for h in st.history])),
                 unconverged=int(sum(not h.converged for h in st.history)), vertices=rod.n)
    result = dict(height=p.height, frequency_hz=freq, **stats)
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(out, "w") as f:
            f["final_x"] = rod.x
            if frames:
                padded = np.full((len(frames), max(len(fr) for fr in frames), 3), np.nan, dtype=np.float32)
                for i, fr in enumerate(frames):
                    padded[i, : len(fr)] = fr
                f.create_dataset("frames", data=padded, compression="gzip", shuffle=True)
                f["times"] = np.array(times)
            f.attrs["index_stable"] = False  # refinement and coarsening renumber vertices
            f["probe_t"] = np.array(az_t)
            f["probe_azimuth"] = np.array(az)
            f.attrs["params"] = json.dumps(asdict(p))
            f.attrs["result"] = json.dumps(result)
        write_html([load_run(out)], out.with_suffix(".html"))
    return result


def pile_height(x, height):
    """Top of the deposited pile: highest vertex more than 2 nozzle heights of thread from the nozzle."""
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(x[::-1], axis=0), axis=1))])[::-1]
    old = arc > 2.0 * height
    return float(x[old, 2].max()) if np.any(old) else 0.0


def coiling_frequency(t, az, t_skip):
    """Mean rotation rate (Hz) of the unwrapped probe azimuth after t_skip."""
    if len(t) < 10:
        return float("nan")
    m = t >= t_skip
    if m.sum() < 10:
        return float("nan")
    phi = np.unwrap(az[m])
    slope = np.polyfit(t[m], phi, 1)[0]
    return abs(slope) / (2 * math.pi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--height", type=float, default=0.03)
    ap.add_argument("--heights", type=str, default=None)
    ap.add_argument("--time", type=float, default=6.0)
    ap.add_argument("--belt", type=float, default=0.0)
    ap.add_argument("--dt", type=float, default=2e-3)
    a = ap.parse_args()
    hs = [float(s) for s in a.heights.split(",")] if a.heights else [a.height]
    for H in hs:
        p = ViscousParams(height=H, sim_time=a.time, belt_speed=a.belt, dt=a.dt)
        tag = f"H{H * 1000:.0f}mm_belt{a.belt * 1000:.0f}mmps_dt{a.dt * 1e3:.2f}ms"
        res = run(p, Path(f"runs/m1/{tag}.h5"))
        print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
