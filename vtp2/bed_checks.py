"""Whole-rod checks of the bed anchors against closed-form adhesion mechanics.

reports/Thread bed adhesion and deformation.md asks for five checks of the cohesive anchors in `contact/bed_bonds.py`
on a real rod, not a single tie: peel at several angles against Kendall's law, lap shear against strength times
area (short bond) and Kendall's zero-angle limit (long bond), lift-off by an end moment against the elastica
detachment condition, the peel force under vertex-spacing refinement, and anchor loads in a printing run. This
module builds a straight elastic strip lying on the bed, anchors it, and loads it with the implicit stepper (time
steps long enough that inertia is negligible, gravity off, no friction). Each check is a threshold under a dead
load (or a held moment), the loading Kendall's energy balance describes: bisection finds the load below which
the bond arrests and above which it peels on.

Closed forms (b the bonded width, G the fracture energy, EA and B the strip's axial and bending stiffness):

    Kendall peel at angle theta:   F (1 - cos theta) + F^2 / (2 EA) = G b
    lap shear, short bond L:       F = tau b L            (bond shorter than the shear cohesive zone)
    lap shear, long bond:          F = sqrt(2 EA G b)     (Kendall at theta = 0)
    end moment:                    peels iff M > M_c = sqrt(2 B G b); the free arm curls at kappa = M / B

Steady peel needs the free arm much longer than the bending length sqrt(B / F) and the cohesive zone resolved by
several vertices, so the default strip is softer than NinjaFlex and the bond tougher than the card's mature value:
E = 1.2 MPa, G = 100 J/m^2, sigma = tau = 1 MPa, b = 30 um. The checks test the anchor mechanics; they are not
material predictions.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .contact import BedBonds, PlaneContact
from .rod import Rod
from .solver import Stepper


@dataclass
class Strip:
    radius: float = 2.5e-4
    E: float = 1.2e6
    density: float = 1200.0
    h0: float = 5e-5          # vertex spacing
    G: float = 100.0          # J/m^2, fracture energy (both modes)
    sigma: float = 1e6        # Pa, peel strength
    tau: float = 1e6          # Pa, shear strength
    width: float = 3e-5       # m, bonded width b
    dt: float = 1e-2          # s; inertia m / dt^2 is negligible against every stiffness here

    @property
    def A(self):
        return math.pi * self.radius**2

    @property
    def B(self):
        return self.E * math.pi * self.radius**4 / 4.0

    @property
    def Gb(self):
        return self.G * self.width


def kendall_force(theta, EA, Gb):
    """Steady peel force at angle theta (radians) from F (1 - cos theta) + F^2 / (2 EA) = G b."""
    c = 1.0 - math.cos(theta)
    a = 1.0 / (2.0 * EA)
    return (-c + math.sqrt(c * c + 4.0 * a * Gb)) / (2.0 * a)


def _voronoi(x):
    el = np.linalg.norm(np.diff(x, axis=0), axis=1)
    ell = np.zeros(x.shape[0])
    ell[:-1] += 0.5 * el
    ell[1:] += 0.5 * el
    return ell


class StripTest:
    """An elastic strip of n_bond anchored vertices followed by n_free free ones, lying along +x on the bed."""

    def __init__(self, s: Strip, n_bond, n_free=1, k_anchor=None):
        self.s = s
        n = n_bond + n_free
        dhat = 0.02 * s.radius
        x = np.zeros((n, 3))
        x[:, 0] = np.arange(n) * s.h0
        x[:, 2] = s.radius + 0.5 * dhat
        self.rod = Rod(x, radius=s.radius, density=s.density, E=s.E, G=s.E / 3.0)
        self.rod.contact_radius = s.radius
        # anchor stiffness: well above the strip's own axial stiffness per edge, so the onset opening is far below
        # the opening at final failure (a rigid-softening cohesive law), as in the printing driver
        k = k_anchor if k_anchor is not None else 50.0 * s.E * s.A / s.h0
        self.bed = BedBonds(sigma=s.sigma, tau=s.tau, W=s.G, G_mature=s.G, width=s.width)
        eligible = np.zeros(n, dtype=bool)
        eligible[:n_bond] = True
        self.bed.detect(x, np.full(n, s.radius), np.full(n, 500.0), 0.0, dhat, k, eligible=eligible)
        self.bed.w[:] = 1.0
        self.plane = PlaneContact(z0=0.0, dhat=dhat, kappa=k / 121.6, mu=0.0)
        self.stepper = Stepper(self.rod, h=s.dt, gravity=(0.0, 0.0, 0.0), plane=self.plane,
                               tol_x=1e-6 * s.h0, extras=[self.bed], max_iter=80)
        self.n_bond = n_bond
        self.T = np.zeros(n)  # skin temperatures: cold, so both modes count and G is the mature value
        self.unconverged = 0

    def step(self, dofs=None, vals=None):
        info = self.stepper.step(dofs, vals)
        self.unconverged += int(not info.converged)
        x = self.rod.x
        self.bed.update_damage(x, _voronoi(x), self.T, 1.0, -1.0)
        return info

    def end_force(self):
        """Force the prescribed end vertex exerts on the strip (the elastic reaction there)."""
        q = self.rod.q()
        _, g, _ = self.rod.elastic(q, psd=False)
        n = self.rod.n
        return g[3 * (n - 1): 3 * n].copy()

    def debonded(self):
        """Number of anchored vertices that have let go, counted from the free end."""
        return self.n_bond - len(self.bed)


class _EndLoad:
    """A dead load F on the last vertex (energy -F . x_end, linear in x)."""

    def __init__(self, F):
        self.F = np.asarray(F, dtype=float)

    def energy(self, x):
        return -float(self.F @ x[-1])

    def gradient_hessian(self, x):
        import scipy.sparse as sp
        n = x.shape[0]
        g = np.zeros((n, 3))
        g[-1] = -self.F
        return g.ravel(), sp.csr_matrix((3 * n, 3 * n))


def dead_load(theta_deg, F, s: Strip | None = None, n_bond=120, arm=3e-3, ramp=40, hold=160):
    """Hang a dead load F at angle theta on the end of a free arm (ramped over `ramp` steps, then held). Kendall's
    law is the energy balance of exactly this test once the arm is straight at theta away from the front, so the
    arm (unbonded, lying on the bed at first) must be several bending lengths sqrt(B / F) long: it swings up to
    the load's direction before the bond starts to peel. The bond peels on iff F exceeds the Kendall force.
    Returns the debonded length after every step."""
    s = s or Strip()
    th = math.radians(theta_deg)
    t = StripTest(s, n_bond, n_free=max(1, int(round(arm / s.h0))))
    load = _EndLoad(np.zeros(3))
    t.stepper.extras.append(load)
    d = np.array([math.cos(th), 0.0, math.sin(th)])
    deb = []
    for k in range(1, ramp + hold + 1):
        load.F = F * min(1.0, k / ramp) * d
        t.step()
        deb.append(t.debonded() * s.h0)
        if not len(t.bed):
            break
    return dict(theta=theta_deg, F=F, debonded=np.array(deb), unconverged=t.unconverged, n_bond=n_bond,
                ramp=ramp, gone=not len(t.bed))


def peeled_on(result, s: Strip):
    """Whether the bond kept peeling during the hold: gone entirely, or still advancing over its last half."""
    if result["gone"]:
        return True
    deb = result["debonded"]
    held = deb[result["ramp"]:]
    if held.size < 4:
        return False
    return bool(held[-1] - held[held.size // 2] > 2.5 * s.h0)


def critical_force(theta_deg, s: Strip | None = None, lo=0.5, hi=1.6, iterations=6, F_ref=None, **kw):
    """Bisect for the dead load at which the bond starts to peel on, in units of F_ref (default: the Kendall force).
    Returns (lo, hi, F_ref, runs): the bond arrests at lo * F_ref and peels on at hi * F_ref."""
    s = s or Strip()
    F_ref = F_ref or kendall_force(math.radians(theta_deg), s.E * s.A, s.Gb)
    runs = []
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        r = dead_load(theta_deg, mid * F_ref, s, **kw)
        on = peeled_on(r, s)
        runs.append((mid, on, float(r["debonded"][-1]), r["unconverged"]))
        if on:
            hi = mid
        else:
            lo = mid
    return lo, hi, F_ref, runs


class _EndMoment:
    """A pure moment M on the last edge in the x-z plane: energy -M phi, phi = atan2(e_z, e_x) of the edge
    e = x[-1] - x[-2]. Its forces stay perpendicular to the edge, so they bend without stretching it (a couple with
    frozen directions would stretch a short edge as it turns, by forces of M / edge length)."""

    def __init__(self, M):
        self.M = float(M)

    def begin(self, x):
        pass

    def energy(self, x):
        e = x[-1] - x[-2]
        return -self.M * math.atan2(e[2], e[0])

    def gradient_hessian(self, x):
        import scipy.sparse as sp
        n = x.shape[0]
        e = x[-1] - x[-2]
        ex, ez = e[0], e[2]
        r2 = ex * ex + ez * ez
        dphi = np.array([-ez, 0.0, ex]) / r2                      # d phi / d e
        g = np.zeros((n, 3))
        g[-1] = -self.M * dphi
        g[-2] = self.M * dphi
        # d2 phi / d e2 in (x, z): [[2 ex ez, ez^2 - ex^2], [ez^2 - ex^2, -2 ex ez]] / r^4
        h = np.zeros((3, 3))
        h[0, 0], h[2, 2] = 2 * ex * ez / r2**2, -2 * ex * ez / r2**2
        h[0, 2] = h[2, 0] = (ez * ez - ex * ex) / r2**2
        Hb = -self.M * h
        i, j = 3 * (n - 2), 3 * (n - 1)
        H = np.zeros((6, 6))
        H[:3, :3], H[3:, 3:], H[:3, 3:], H[3:, :3] = Hb, Hb, -Hb, -Hb
        idx = np.r_[i:i + 3, j:j + 3]
        rows, cols = np.meshgrid(idx, idx, indexing="ij")
        return g.ravel(), sp.csr_matrix((H.ravel(), (rows.ravel(), cols.ravel())), shape=(3 * n, 3 * n))


def moment_liftoff(M_over_Mc, s: Strip | None = None, n_bond=80, n_free=2, steps=300, ramp=50):
    """Load the free end with a moment ramped to M = M_over_Mc * sqrt(2 B G b) over `ramp` steps and held; returns
    the debonded length over time and the curvature of the free arm."""
    s = s or Strip()
    Mc = math.sqrt(2.0 * s.B * s.Gb)
    t = StripTest(s, n_bond, n_free=n_free)
    couple = _EndMoment(0.0)
    t.stepper.extras.append(couple)
    deb = []
    for k in range(1, steps + 1):
        couple.M = M_over_Mc * Mc * min(1.0, k / ramp)
        couple.begin(t.rod.x)
        t.step()
        deb.append(t.debonded() * s.h0)
    # curvature of the free arm: turning angle over arc length, between the front and the loaded edge
    x = t.rod.x
    first_free = t.n_bond - t.debonded()
    seg = x[first_free + 1: -1]
    kappa = float("nan")
    if seg.shape[0] >= 4:
        e = np.diff(seg, axis=0)
        ang = np.unwrap(np.arctan2(e[:, 2], e[:, 0]))
        kappa = float((ang[-1] - ang[0]) / np.sum(np.linalg.norm(e, axis=1)[1:]))
    return dict(M_over_Mc=M_over_Mc, Mc=Mc, debonded=np.array(deb), kappa=kappa, kappa_expected=M_over_Mc * Mc / s.B,
                unconverged=t.unconverged)


def critical_moment(s: Strip | None = None, lo=0.5, hi=1.6, iterations=6, steps=200, ramp=40):
    """Bisect for the held end moment, in units of M_c = sqrt(2 B G b), above which the bond peels on."""
    s = s or Strip()
    runs = []
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        r = moment_liftoff(mid, s, steps=steps, ramp=ramp)
        held = r["debonded"][ramp:]
        on = bool(held[-1] - held[held.size // 2] > 2.5 * s.h0) or held[-1] >= 0.9 * 80 * s.h0
        runs.append((mid, on, float(r["debonded"][-1]), r["unconverged"], r["kappa"] / r["kappa_expected"]))
        if on:
            hi = mid
        else:
            lo = mid
    return lo, hi, runs


def run_all(iterations=6, verbose=True):
    """Every check; returns a list of rows (name, expected, arrests at, peels on, unit, unconverged steps)."""
    import time
    s = Strip()
    EA = s.E * s.A
    rows = []

    def report(name, lo, hi, ref, runs, unit="N", extra=""):
        unconv = sum(r[3] for r in runs)
        rows.append(dict(check=name, expected=ref, arrests=lo * ref, peels=hi * ref, unit=unit,
                         ratio_lo=lo, ratio_hi=hi, unconverged=unconv, note=extra))
        if verbose:
            print(f"{name:44s} expected {ref:.4g} {unit}: arrests at {lo:.3f}x, peels on at {hi:.3f}x "
                  f"({unconv} unconverged steps) {extra}", flush=True)

    t0 = time.perf_counter()
    for th in (90, 60, 30):
        lo, hi, ref, runs = critical_force(th, s, iterations=iterations)
        F_rigid = s.Gb / (1.0 - math.cos(math.radians(th)))
        report(f"peel at {th} deg (Kendall)", lo, hi, ref, runs,
               extra=f"[without the stretch term: {F_rigid:.4g} N]")
    lo, hi, ref, runs = critical_force(0, s, F_ref=math.sqrt(2.0 * EA * s.Gb), iterations=iterations)
    report("lap shear, long bond (sqrt(2 EA G b))", lo, hi, ref, runs)
    n_short = 5
    F_short = s.tau * s.width * (n_short - 0.5) * s.h0   # the end anchor has half a vertex length
    lo, hi, ref, runs = critical_force(0, s, F_ref=F_short, n_bond=n_short, iterations=iterations)
    report(f"lap shear, short bond {(n_short - 0.5) * s.h0 * 1e3:.3f} mm (tau b L)", lo, hi, ref, runs)
    lo, hi, runs = critical_moment(s, iterations=iterations)
    Mc = math.sqrt(2.0 * s.B * s.Gb)
    curv = [r[4] for r in runs if np.isfinite(r[4])]
    report("end moment (sqrt(2 B G b))", lo, hi, Mc, runs, unit="N m",
           extra=f"[free-arm curvature / (M / B): {min(curv):.3f}-{max(curv):.3f}]" if curv else "")
    for h0 in (1e-4, 5e-5, 2.5e-5):
        sh = Strip(h0=h0)
        lo, hi, ref, runs = critical_force(90, sh, iterations=iterations, n_bond=int(round(6e-3 / h0)))
        report(f"peel at 90 deg, vertex spacing {h0 * 1e6:.0f} um", lo, hi, ref, runs)
    if verbose:
        print(f"all checks: {time.perf_counter() - t0:.0f} s")
    return rows
