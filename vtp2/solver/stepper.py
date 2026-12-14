"""Implicit time step: minimize one incremental potential with Newton and a collision-aware line search.

Phi(q) = sum_i m_i |x_i - x_tilde_i|^2 / (2 h^2) + E_elastic(q) + kappa_s B_self(x) + plane barrier + friction,
with x_tilde = x_n + h v_n + h^2 g (backward Euler; gravity enters through x_tilde).
Every line-search iterate is intersection free: the step is first cut to the collision-free fraction.

Prescribed degrees of freedom (the thread clamped at the nozzle) are normally set to their targets before the
solve. When that jump would collide (the moving nozzle sweeping the clamped thread, or a collider attached to
it, into another strand), the step instead starts from where they are and pulls them to their targets with a
stiff penalty, so the collision-aware line search moves them and pushes the obstacle aside.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


class InfeasibleStepError(RuntimeError):
    """The step starts where the incremental potential is not finite (strands or the bed interpenetrating, a
    folded-back edge), so no admissible point exists. The cause is a change made between steps: remeshing,
    insertion or prescribed motion. Raised instead of returning a frozen step reported as converged."""


@dataclass
class StepInfo:
    iterations: int = 0
    converged: bool = False
    line_search_cuts: int = 0
    min_alpha: float = 1.0
    contacts: int = 0
    projected_fallbacks: int = 0
    stalled: bool = False
    stall_probe: dict | None = None
    soft_prescribed: bool = False      # the prescribed jump would collide: targets reached through a penalty
    prescribed_residual: float = 0.0   # largest distance left between a softly prescribed dof and its target
    tolerated_overlaps: int = 0        # pre-existing overlaps the contact models held back this step
    seconds: float = 0.0
    phase_seconds: dict = field(default_factory=dict)


class Stepper:
    def __init__(self, rod, h, gravity=(0.0, 0.0, -9.81), self_contact=None, plane=None,
                 tol_x=None, tol_theta=1e-7, max_iter=50, true_hessian_first=True, extras=None,
                 predictor=True):
        self.rod = rod
        self.h = float(h)
        self.gravity = np.asarray(gravity, dtype=float)
        self.self_contact = self_contact
        self.plane = plane
        self.tol_x = tol_x
        self.tol_theta = tol_theta
        self.max_iter = max_iter
        self.true_hessian_first = true_hessian_first
        self.predictor = predictor
        self.debug = False
        self.gap_fraction = 1e-3   # stiffen the barrier when a gap below this fraction of dhat keeps shrinking
        self._prev_gap = None
        self._prev_plane_gap = None
        self._had_contact = False
        self.kappa_max = 1e12
        self.extras = list(extras) if extras else []  # energy(x), gradient_hessian(x), optional step_size(x0, x1)
        self.history = []
        self._soft = None          # (dofs, targets, stiffness) of prescribed dofs reached through a penalty
        self.soft_stiffness_factor = 1e3  # penalty stiffness / largest diagonal entry of the Hessian

    # ---------------------------------------------------------------- potential

    def _inertia(self, x, x_tilde, m):
        dx = x - x_tilde
        return 0.5 * float(np.sum(m[:, None] * dx * dx)) / self.h**2

    def total_energy(self, q, x_tilde, m, col=None):
        rod = self.rod
        x, _ = rod.split(q)
        e = self._inertia(x, x_tilde, m) + rod.elastic(q, value_only=True)
        if self.self_contact is not None:
            e += self.self_contact.energy(x, col)
        if self.plane is not None:
            e += self.plane.energy(x, self._r_plane)
        for ex in self.extras:
            e += ex.energy(x)
        if self._soft is not None:
            dofs, targets, k = self._soft
            e += 0.5 * k * float(np.sum((q[dofs] - targets) ** 2))
        return e

    def _collision_alpha(self, x0, x1, r):
        """Largest collision-free fraction of the move x0 -> x1 over thread contact, the bed and the extras."""
        alpha = 1.0
        sc = self.self_contact
        if sc is not None:
            sc.build_candidates(x0, x1)
            alpha = min(alpha, sc.step_size(x0, x1))
        if self.plane is not None:
            alpha = min(alpha, self.plane.step_size(x0, x1, r))
        for ex in self.extras:
            if hasattr(ex, "step_size"):
                alpha = min(alpha, ex.step_size(x0, x1))
        return alpha

    def _grad_hess(self, q, x_tilde, m, timers, psd=True):
        rod = self.rod
        n = rod.n
        nd = rod.ndof
        x, _ = rod.split(q)
        t0 = time.perf_counter()
        _, g, H = rod.elastic(q, psd=psd)
        timers["elastic"] = timers.get("elastic", 0.0) + time.perf_counter() - t0
        gi = (m[:, None] * (x - x_tilde)).ravel() / self.h**2
        g[: 3 * n] += gi
        diag = np.zeros(nd)
        diag[: 3 * n] = np.repeat(m, 3) / self.h**2
        H = H + sp.diags(diag)
        contacts = 0
        if self.self_contact is not None:
            t0 = time.perf_counter()
            gc, Hc, contacts = self.self_contact.gradient_hessian(x)
            g[: 3 * n] += gc
            H = H + _pad(Hc, nd)
            timers["contact"] = timers.get("contact", 0.0) + time.perf_counter() - t0
        if self.plane is not None:
            gp, Hp = self.plane.gradient_hessian(x, self._r_plane)
            g[: 3 * n] += gp
            H = H + _pad(Hp, nd)
        for ex in self.extras:
            ge, He = ex.gradient_hessian(x)
            g[: 3 * n] += ge
            H = H + _pad(He, nd)
        if self._soft is not None:
            dofs, targets, k = self._soft
            g[dofs] += k * (q[dofs] - targets)
            dk = np.zeros(nd)
            dk[dofs] = k
            H = H + sp.diags(dk)
        return g, H.tocsr(), contacts

    def _balance_kappa(self, q, x_tilde, m):
        """IPC's initial stiffness: balance the barrier gradient against the elastic + inertial gradient."""
        import ipctk
        sc = self.self_contact
        if not hasattr(sc, "potential"):
            return False  # TubeContact: stiffness is sized from the load at setup and adapted by gap
        rod = self.rod
        x, _ = rod.split(q)
        col = sc.collisions(x)
        if len(col) == 0:
            return False
        _, g, _ = rod.elastic(q, psd=False)
        ge = g[: 3 * rod.n] + (m[:, None] * (x - x_tilde)).ravel() / self.h**2
        gb = np.asarray(sc.potential.gradient(col, sc.mesh, np.asfortranarray(x)))
        bbox = float(np.linalg.norm(x.max(axis=0) - x.min(axis=0)))
        k0, kmax = ipctk.initial_barrier_stiffness(bbox, ipctk.ClampedLogBarrier(), sc.dhat, float(np.mean(m)),
                                                   ge, gb, dmin=sc.thickness)
        self._kappa_max = kmax
        if k0 > sc.kappa:
            sc.kappa = float(k0)
            return True
        return False

    def _adapt_barrier_stiffness(self, q):
        """Double the stiffness only while the smallest gap is both tiny and still shrinking (IPC)."""
        x, _ = self.rod.split(q)
        changed = False
        sc = self.self_contact
        if sc is not None:
            gap = sc.min_gap(x)
            prev = self._prev_gap
            self._prev_gap = gap
            kmax = getattr(self, "_kappa_max", self.kappa_max)
            if gap < self.gap_fraction * sc.dhat and prev is not None and gap < prev and sc.kappa < kmax:
                sc.kappa = min(2.0 * sc.kappa, kmax)
                changed = True
        if self.plane is not None:
            gap = float(np.min(x[:, 2] - self.plane.z0 - self._r_plane))
            prev = self._prev_plane_gap
            self._prev_plane_gap = gap
            if gap < self.gap_fraction * self.plane.dhat and prev is not None and gap < prev                     and self.plane.kappa < self.kappa_max:
                self.plane.kappa *= 2.0
                changed = True
        return changed

    def _infeasibility_report(self, q):
        rod = self.rod
        x, _ = rod.split(q)
        parts = {"elastic": rod.elastic(q, value_only=True)}
        sc = self.self_contact
        if sc is not None:
            sc.build_candidates(x)
            parts["thread contact"] = sc.energy(x)
        if self.plane is not None:
            parts["bed"] = self.plane.energy(x, self._r_plane)
        for k, ex in enumerate(self.extras):
            parts[f"{type(ex).__name__} {k}"] = ex.energy(x)
        bad = [k for k, v in parts.items() if not np.isfinite(v)]
        msg = f"the step starts at an inadmissible state ({', '.join(bad) or 'total energy'} not finite)"
        if "thread contact" in bad and len(sc.candidates):
            d = sc.gaps(x) if hasattr(sc, "gaps") else sc.distances(x) - sc.thickness
            i = int(np.argmin(d))
            v, a, b = (int(c) for c in sc.candidates[i])
            msg += f"; thread gap {d[i]:.3e} m between vertex {v} and segment ({a}, {b})"
        if "bed" in bad:
            gaps = x[:, 2] - self.plane.z0 - self._r_plane
            msg += f"; bed gap {gaps.min():.3e} m at vertex {int(np.argmin(gaps))}"
        if "elastic" in bad and rod.n > 2:
            e = np.diff(x, axis=0)
            u = e / np.maximum(np.linalg.norm(e, axis=1, keepdims=True), 1e-300)
            turn = np.degrees(np.arccos(np.clip(np.sum(u[:-1] * u[1:], axis=1), -1.0, 1.0)))
            msg += f"; sharpest turn {turn.max():.1f} deg at vertex {int(np.argmax(turn)) + 1}"
        return msg + ". It was created between steps (remeshing, insertion or prescribed motion)."

    def _solve(self, A, g, timers):
        t0 = time.perf_counter()
        try:
            p = spla.spsolve(A.tocsc(), -g)
            if not np.all(np.isfinite(p)):
                p = None
        except RuntimeError:
            p = None
        timers["solve"] = timers.get("solve", 0.0) + time.perf_counter() - t0
        return p

    # ---------------------------------------------------------------- one step

    def step(self, prescribed_dofs=None, prescribed_values=None):
        """Advance one step. prescribed_dofs get prescribed_values at the end of the step."""
        rod = self.rod
        t_start = time.perf_counter()
        info = StepInfo()
        timers = info.phase_seconds
        rod.prepare_step(self.h)
        m = rod.mass
        x_n = rod.x.copy()
        x_tilde = x_n + self.h * rod.v + self.h**2 * self.gravity[None, :]
        q = rod.q()
        free = np.ones(rod.ndof, dtype=bool)
        self._soft = None
        tol_x = self.tol_x if self.tol_x is not None else 1e-6 * float(np.min(rod.ebar))
        r = rod.vertex_radius() if rod.contact_radius is None else np.broadcast_to(
            np.asarray(rod.contact_radius, dtype=float), (rod.n,)).copy()
        if self.plane is not None:
            gap0 = x_n[:, 2] - self.plane.z0
            if rod.contact_radius is None:
                # radii are lagged (volume conservation re-thickens compressed edges between steps); never let
                # the radius used for bed contact start a step inside the barrier's singularity
                r = np.minimum(r, gap0 - 0.1 * self.plane.dhat)
            else:
                # a fixed contact radius does not change between steps, and the line search kept every gap
                # positive, so lowering it each step would only let a steadily loaded vertex ratchet into the
                # bed (0.1 dhat per step); guard only a start exactly on the bed and let the barrier stiffen
                r = np.minimum(r, gap0 - 1e-6 * self.plane.dhat)
            self.plane.begin_step(x_n, r, self.h)
        self._r_plane = r
        sc = self.self_contact
        if sc is not None and hasattr(sc, "begin_step"):
            sc.begin_step(x_n)  # freeze what the contact model measures along the threads for this step
        if prescribed_dofs is not None and len(prescribed_dofs):
            pd = np.asarray(prescribed_dofs, dtype=int)
            pv = np.asarray(prescribed_values, dtype=float)
            q_jump = q.copy()
            q_jump[pd] = pv
            x0, x1 = rod.split(q)[0], rod.split(q_jump)[0]
            admissible = self._collision_alpha(x0, x1, r) >= 1.0
            if admissible:
                if sc is not None:
                    sc.build_candidates(x1)
                admissible = bool(np.isfinite(self.total_energy(q_jump, x_tilde, m)))
            if admissible:
                q = q_jump
                free[pd] = False
            else:
                # the jump would collide: keep the rotation dofs prescribed (they move no vertex) and reach the
                # position targets through a penalty, starting from the admissible current state
                pos = pd < 3 * rod.n
                q[pd[~pos]] = pv[~pos]
                free[pd[~pos]] = False
                self._soft = (pd[pos], pv[pos], 0.0)
                if sc is not None:
                    sc.build_candidates(rod.split(q)[0])
                _, H0, _ = self._grad_hess(q, x_tilde, m, timers, psd=True)
                k_bc = self.soft_stiffness_factor * float(np.max(H0.diagonal()[: 3 * rod.n]))
                self._soft = (pd[pos], pv[pos], k_bc)
                info.soft_prescribed = True
        if self.predictor:
            # start Newton from x_n + h v_n where that path is intersection free (backtracking otherwise)
            n = rod.n
            qp = q.copy()
            qp[: 3 * n] = (x_n + self.h * rod.v).ravel()
            qp[~free] = q[~free]
            xa, xb = rod.split(q)[0], rod.split(qp)[0]
            beta = self._collision_alpha(xa, xb, r)
            q_try = q + 0.9 * beta * (qp - q) if beta < 1.0 else qp
            if sc is not None:
                sc.build_candidates(rod.split(q_try)[0])
            if np.isfinite(self.total_energy(q_try, x_tilde, m)):
                q = q_try  # use the predictor only if it lands at a finite (barrier-admissible) energy
        if sc is not None:
            sc.build_candidates(rod.split(q)[0])
            if self._balance_kappa(q, x_tilde, m):
                self._had_contact = True
        nd = rod.ndof
        is_pos = np.zeros(nd, dtype=bool)
        is_pos[: 3 * rod.n] = True
        e_cur = None
        for it in range(self.max_iter):
            # Newton direction from the true elastic Hessian (inertia usually keeps it positive definite);
            # fall back to per-element PSD projection when that direction is not a descent direction
            # with positive curvature.
            p_f = None
            if self.true_hessian_first:
                g, H, contacts = self._grad_hess(q, x_tilde, m, timers, psd=False)
                p_f = self._solve(H[free][:, free], g[free], timers)
                if p_f is not None:
                    curv = float(p_f @ (H[free][:, free] @ p_f))
                    if not (float(g[free] @ p_f) < 0 and curv > 0):
                        p_f = None
                        info.projected_fallbacks += 1
            if p_f is None:
                g, H, contacts = self._grad_hess(q, x_tilde, m, timers, psd=True)
                p_f = self._solve(H[free][:, free], g[free], timers)
                if p_f is None:
                    p_f = -g[free] / np.maximum(H[free][:, free].diagonal(), 1e-12)
            info.contacts = contacts
            if sc is not None and contacts and not self._had_contact:
                # first contact of this run: set the stiffness by load balance, then rebuild the direction
                self._had_contact = True
                if self._balance_kappa(q, x_tilde, m):
                    e_cur = None
                    continue
            p = np.zeros(nd)
            p[free] = p_f
            x0 = rod.split(q)[0]
            x1 = rod.split(q + p)[0]
            t0 = time.perf_counter()
            alpha = self._collision_alpha(x0, x1, r)
            timers["ccd"] = timers.get("ccd", 0.0) + time.perf_counter() - t0
            # always re-evaluate: the candidate set was just rebuilt for this sweep, and a value cached from
            # the previous sweep can differ by more than the predicted decrease
            e0 = self.total_energy(q, x_tilde, m)
            if not np.isfinite(e0):
                # accepted iterates always have finite energy, so this is the starting state: report it rather
                # than let the round-off test below (true for any slope when e0 is infinite) freeze the step
                raise InfeasibleStepError(self._infeasibility_report(q))
            slope = float(g @ p)
            roundoff = alpha == 1.0 and abs(slope) < 1e-12 * max(abs(e0), 1e-300)
            if roundoff:
                # the predicted decrease is below the round-off of the total energy and the full step is
                # admissible: energy comparisons are noise now, so take the step and stop
                qt = q + alpha * p
                et = self.total_energy(qt, x_tilde, m)
                q, e_cur = qt, et
                info.iterations = it + 1
                info.converged = True
                break
            while True:
                qt = q + alpha * p
                et = self.total_energy(qt, x_tilde, m)
                if et <= e0 + 1e-4 * alpha * min(slope, 0.0):
                    break
                alpha *= 0.5
                info.line_search_cuts += 1
                if alpha < 1e-10:
                    qt, et, alpha = q, e0, 0.0  # no acceptable point: stay put
                    break
            info.min_alpha = min(info.min_alpha, alpha)
            q = qt
            e_cur = et
            if self._adapt_barrier_stiffness(q):
                e_cur = None  # the potential changed; re-evaluate before the next line search
            info.iterations = it + 1
            step = alpha * p
            if e_cur is None:
                continue
            if alpha < 1e-8:
                info.stalled = True  # no progress is not convergence
                if self.debug:
                    info.stall_probe = dict(slope=slope, e0=e0, roundoff_ratio=abs(slope) / max(abs(e0), 1e-300),
                                            dE=[(a, self.total_energy(q + a * p, x_tilde, m) - e0)
                                                for a in (1e-2, 1e-4, 1e-6, 1e-8)],
                                            e0_fresh=self.total_energy(q, x_tilde, m))
                break
            # converged when the Newton direction itself is small: a step cut short by the collision-free bound
            # is small without the iterate being near equilibrium
            if np.max(np.abs(p[is_pos])) < tol_x and np.max(np.abs(p[~is_pos]), initial=0.0) < self.tol_theta:
                info.converged = True
                break
        info.tolerated_overlaps = int(getattr(sc, "tolerated", 0) or 0) + sum(
            int(getattr(ex, "tolerated", 0) or 0) for ex in self.extras)
        if self._soft is not None:
            dofs, targets, _ = self._soft
            info.prescribed_residual = float(np.max(np.abs(q[dofs] - targets))) if len(dofs) else 0.0
            self._soft = None
        rod.commit(q, self.h)
        info.seconds = time.perf_counter() - t_start
        self.history.append(info)
        return info


def rod_vertex_radius(rod):
    return rod.vertex_radius()


def _pad(A, n):
    A = A.tocoo()
    return sp.csr_matrix((A.data, (A.row, A.col)), shape=(n, n))
