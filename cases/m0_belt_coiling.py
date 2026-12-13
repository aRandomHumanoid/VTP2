"""M0 case: an elastic rod fed through a clamped guide onto a moving belt (after Jawed et al. 2014).

Usage:
    python cases/m0_belt_coiling.py --ratio 0.5 --time 6 --out runs/m0/ratio_0.50.h5
    python cases/m0_belt_coiling.py --sweep 0,0.2,0.4,0.6,0.8,1.0 --time 8

The belt moves at ratio * feed speed. The laid-down pattern is read from the rod vertices resting
on the belt at the end of the run.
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
class BeltParams:
    radius: float = 1.5e-3        # m
    density: float = 1200.0       # kg/m^3
    E: float = 1.3e6              # Pa
    poisson: float = 0.5
    height: float = 0.2           # guide exit above the belt, m
    feed_speed: float = 0.04      # m/s
    ratio: float = 0.0            # belt speed / feed speed
    mu_belt: float = 0.5
    edge: float = 1.5e-3          # m
    dt: float = 5e-3              # s
    sim_time: float = 30.0        # s
    newton_tol: float = 1e-3      # Newton stops when no position moves more than this * edge
    save_every: float = 0.05      # s
    seed: int = 0

    @property
    def gravito_bending_length(self):
        return (self.E * self.radius**2 / (4 * self.density * 9.81)) ** (1.0 / 3.0)


def build(p: BeltParams):
    r = p.radius
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, p.height), axis=(0, 0, -1), speed=p.feed_speed)
    # start with the rod already hanging from the guide exit to just above the belt
    n0 = int((p.height - 3 * r) / p.edge)
    rod = NozzleFeeder.initial_rod(nozzle, p.edge, n0, radius=r, density=p.density, E=p.E,
                                   G=p.E / (2 * (1 + p.poisson)))
    feeder = NozzleFeeder(rod, nozzle, p.edge)
    # a tiny lateral imperfection on the hanging part breaks the symmetry of a perfectly vertical landing
    rng = np.random.default_rng(p.seed)
    rod.x[:-2, :2] += 1e-3 * r * rng.standard_normal((rod.n - 2, 2))
    dhat = 0.02 * r
    sc = SelfContact(thickness=2 * r, dhat=dhat, kappa=1.0)
    weight = p.density * 9.81 * math.pi * r**2 * 20 * r
    kappa = max(initial_kappa(rod, dhat, 2 * r)[0], sc.kappa_for_load(weight))
    sc.kappa = kappa
    sc.set_topology(rod.x, edge_len=p.edge)
    plane = PlaneContact(z0=0.0, dhat=dhat, kappa=weight / dhat, mu=p.mu_belt,
                         velocity=(p.ratio * p.feed_speed, 0.0), eps_v=1e-2 * p.feed_speed)
    st = Stepper(rod, h=p.dt, self_contact=sc, plane=plane, tol_x=p.newton_tol * p.edge)
    return rod, feeder, st, sc


def run(p: BeltParams, out: Path | None = None, verbose=True):
    rod, feeder, st, sc = build(p)
    n_steps = int(round(p.sim_time / p.dt))
    every = max(1, int(round(p.save_every / p.dt)))
    frames, times = [], []
    t0 = time.perf_counter()
    min_sep = math.inf
    for k in range(1, n_steps + 1):
        t = k * p.dt
        dofs, vals, inserted = feeder.before_step(p.dt)
        if inserted:
            sc.set_topology(rod.x, edge_len=p.edge)
        info = st.step(dofs, vals)
        feeder.after_step(p.dt)
        if not info.converged:
            print(f"step {k}: Newton did not converge ({info.iterations} iterations)")
        if k % every == 0:
            frames.append(rod.x.copy())
            times.append(t)
            min_sep = min(min_sep, sc.min_separation_ratio(rod.x))
            if verbose and k % (every * 20) == 0:
                its = np.mean([h.iterations for h in st.history[-every * 20:]])
                print(f"t={t:6.2f} s  steps/s={k / (time.perf_counter() - t0):6.1f}  "
                      f"newton={its:4.1f}  contacts={info.contacts}  min_sep/required={min_sep:.4f}",
                      flush=True)
    wall = time.perf_counter() - t0
    stats = profile_summary(st.history)
    # distance / required distance (the thickness, or the chord for same-thread pairs within a half-turn)
    stats.update(wall_seconds=wall, min_separation_over_required=min_sep)
    pattern = analyze(rod.x, p)
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(out, "w") as f:
            nmax = max(fr.shape[0] for fr in frames)
            padded = np.full((len(frames), nmax, 3), np.nan, dtype=np.float32)
            for i, fr in enumerate(frames):
                padded[i, : fr.shape[0]] = fr
            f["frames"] = padded
            f["times"] = np.array(times)
            f["final_x"] = rod.x
            f.attrs["params"] = json.dumps(asdict(p))
            f.attrs["stats"] = json.dumps(stats)
            f.attrs["pattern"] = json.dumps(pattern)
            f.attrs["index_stable"] = True  # no remeshing: a vertex keeps its index
        write_html([load_run(out)], out.with_suffix(".html"))
    return stats, pattern


def profile_summary(history):
    its = np.array([h.iterations for h in history])
    secs = np.array([h.seconds for h in history])
    phases = {}
    for h in history:
        for k, v in h.phase_seconds.items():
            phases[k] = phases.get(k, 0.0) + v
    return dict(steps=len(history), newton_mean=float(its.mean()), newton_max=int(its.max()),
                ms_per_step=1e3 * float(secs.mean()), ms_per_iteration=1e3 * float(secs.sum() / its.sum()),
                unconverged=int(sum(not h.converged for h in history)),
                phase_share={k: v / secs.sum() for k, v in phases.items()})


# ------------------------------------------------------------------------ pattern analysis

def laid_curve(x, p: BeltParams):
    """Ordered xy points of the rod lying on the belt (within half a radius of contact)."""
    on = x[:, 2] < 1.5 * p.radius
    idx = np.nonzero(on)[0]
    return x[idx, :2], idx


def _segments_cross(p1, p2, q1, q2):
    def orient(a, b, c):
        return np.sign((b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0]))
    return (orient(p1, p2, q1) * orient(p1, p2, q2) < 0) & (orient(q1, q2, p1) * orient(q1, q2, p2) < 0)


def count_self_crossings(c, skip=3):
    n = len(c) - 1
    count = 0
    for i in range(n):
        j = np.arange(i + skip, n)
        if j.size == 0:
            break
        count += int(np.sum(_segments_cross(c[i][None], c[i + 1][None], c[j], c[j + 1])))
    return count


def analyze(x, p: BeltParams):
    c, idx = laid_curve(x, p)
    if len(c) < 10:
        return dict(pattern="none", laid_points=len(c))
    # drop the first 20% of the laid length (start-up transient)
    c = c[len(c) // 5:]
    amp_y = 0.5 * float(np.ptp(c[:, 1]))
    crossings = count_self_crossings(c)
    length = float(np.sum(np.linalg.norm(np.diff(c, axis=0), axis=1)))
    span_x = float(np.ptp(c[:, 0]))
    Lgb = p.gravito_bending_length
    # winding: total turning of the laid curve's tangent, in turns. Loops (stacked in place on a static belt,
    # or translated) wind steadily; meanders oscillate with little net turning.
    tang = np.diff(c, axis=0)
    ang = np.unwrap(np.arctan2(tang[:, 1], tang[:, 0]))
    winding = float((ang[-1] - ang[0]) / (2 * math.pi)) if len(ang) > 1 else 0.0
    if abs(winding) >= 1.0 or crossings >= 2:
        label = "coiling (loops)"
    elif amp_y > 0.1 * Lgb:
        label = "meandering"
    else:
        label = "straight"
    # coil radius: radius of the circle fitted to the laid points (meaningful for coiling)
    A = np.column_stack([2 * c, np.ones(len(c))])
    b = np.sum(c**2, axis=1)
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    R_fit = float(math.sqrt(max(sol[2] + sol[0] ** 2 + sol[1] ** 2, 0.0)))
    return dict(pattern=label, winding_turns=winding, crossings=crossings, amplitude_y=amp_y, laid_length=length, span_x=span_x,
                circle_fit_radius=R_fit, L_gb=Lgb, R_over_Lgb=R_fit / Lgb, amp_over_Lgb=amp_y / Lgb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ratio", type=float, default=0.0)
    ap.add_argument("--time", type=float, default=30.0)
    ap.add_argument("--sweep", type=str, default=None)
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--reanalyze", type=str, default=None, help="glob of saved runs to re-classify")
    a = ap.parse_args()
    if a.reanalyze:
        import glob
        for f in sorted(glob.glob(a.reanalyze)):
            with h5py.File(f) as h:
                prm = BeltParams(**json.loads(h.attrs["params"]))
                print(json.dumps(dict(run=f, ratio=prm.ratio, pattern=analyze(h["final_x"][...], prm))), flush=True)
        return
    ratios = [float(s) for s in a.sweep.split(",")] if a.sweep else [a.ratio]
    for ratio in ratios:
        p = BeltParams(ratio=ratio, sim_time=a.time)
        out = Path(a.out) if (a.out and not a.sweep) else Path(f"runs/m0/belt_ratio_{ratio:.2f}.h5")
        stats, pattern = run(p, out)
        print(json.dumps(dict(ratio=ratio, stats=stats, pattern=pattern), indent=1), flush=True)


if __name__ == "__main__":
    main()
