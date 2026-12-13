"""The nozzle tip as a moving rigid collider: its flat face and cone keep deposited thread out.

The tip is axisymmetric about the extrusion axis d (unit, pointing out of the nozzle) and is attached to the
thread's anchor vertex at the exit (the rod's last vertex, p = x[-1]), so it moves exactly as the nozzle does
and, when the anchor is a free unknown, moves with the Newton iterates. In local coordinates, a = -(y . d) is
the height above the exit plane and rho the distance from the axis, for y = x - p. The solid is

    a >= 0 and rho <= min(R_tip + a tan(beta), R_body),

a flat face of radius R_tip at the exit, a cone of half-angle beta, and the nozzle body of radius R_body above
it, joined (as the smaller of the two distances) with an optional stub below the face: the clamped thread at
the exit, a capsule of radius r_stub = the thread radius around the axis from the exit to L_stub = the clamped
edge's longest length, so its distance minus r is exactly thread contact's gap to that edge. With the stub the clamped edge can leave thread-thread contact
(TubeContact.inactive_tail) without leaving a hole: older thread is kept a full thread thickness from it.
A vertex at gap g = sdf - r (r the thread's contact radius) adds IPC's log barrier kappa * b(g, dhat).

The last part of the thread, within exempt_length of arc from the exit, is the extrudate leaving the bore and
is exempt; everything older is kept out. exempt_length must stay inside thread contact's exclusion window, so
that thread is always handled by one of the two. Thread pushed by the nozzle therefore moves aside, as the design
document asks for z-dips and for strands that spring back over new thread.

The Hessian keeps only the positive term kappa b''(g) n n^T (the face's and cone's curvature term carries
b' < 0 and would make it indefinite). step_size is conservative advancement on the relative motion of each
vertex and the anchor: the signed distance is 1-Lipschitz, so a gap closes no faster than that motion.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp

from .barrier import barrier, barrier_d1, barrier_d2


class NozzleCollider:
    def __init__(self, tip_radius, half_angle, body_radius, radius, dhat, kappa=1.0, exempt_length=0.0,
                 axis=(0.0, 0.0, -1.0), stub_length=0.0, stub_radius=None):
        self.R_tip = float(tip_radius)
        self.tan_b = math.tan(float(half_angle))
        self.R_body = max(float(body_radius), self.R_tip)
        self.a1 = (self.R_body - self.R_tip) / self.tan_b if self.tan_b > 0 else 0.0  # height where the cone ends
        self.radius = float(radius)
        self.dhat = float(dhat)
        self.kappa = float(kappa)
        self.exempt_length = float(exempt_length)
        self.L_stub = float(stub_length)
        self.r_stub = float(radius if stub_radius is None else stub_radius) if self.L_stub > 0 else 0.0
        self.shrink = 0.1
        self.n_exempt = 1          # the anchor itself, at least
        self.skip = np.zeros(0, dtype=int)  # vertices just past the exempt length that are not yet clear of the tip
        self.set_axis(axis)

    def set_axis(self, axis):
        d = np.asarray(axis, dtype=float)
        self.d = d / np.linalg.norm(d)

    def begin_step(self, x, axis=None):
        """Fix this step's exempt extrudate (the last vertices within exempt_length of arc from the exit), and
        hold back thread just past it (within a thread thickness of arc) until it is clear of the tip: extrudate
        coiling tightly under the nozzle can reach the exempt length while touching the stub, and joining then
        would start the step inside the barrier. Once in, the barrier keeps it clear, so it stays in."""
        if axis is not None:
            self.set_axis(axis)
        seg = np.linalg.norm(np.diff(x[::-1], axis=0), axis=1)  # edge lengths from the anchor backwards
        arc = np.concatenate([[0.0], np.cumsum(seg)])[::-1]      # arc from the exit, per vertex
        self.n_exempt = int(max(3, np.count_nonzero(arc <= self.exempt_length)))
        self.skip = np.zeros(0, dtype=int)
        m = max(x.shape[0] - self.n_exempt, 0)
        band = np.nonzero(arc[:m] <= self.exempt_length + 2.0 * self.radius)[0]
        if band.size:
            g = self.gaps(x)[band]
            self.skip = band[g <= 1e-3 * self.dhat]

    def _ids(self, n):
        ids = np.arange(max(n - self.n_exempt, 0))
        return np.setdiff1d(ids, self.skip, assume_unique=True) if self.skip.size else ids

    # ---------------------------------------------------------------- geometry

    def _local(self, x):
        """Candidate vertices, offsets y, height a, radial vector and rho for the vertices the tip acts on."""
        ids = self._ids(x.shape[0])
        y = x[ids] - x[-1][None, :]
        yd = y @ self.d
        radial = y - yd[:, None] * self.d[None, :]
        return ids, y, -yd, radial, np.linalg.norm(radial, axis=1)

    def _sdf(self, rho, a):
        """Signed distance to the tip's (rho, a) profile and the outward unit normal (n_rho, n_a)."""
        q = np.stack([rho, a], axis=1)
        best = np.full(rho.shape, np.inf)
        cp = np.zeros_like(q)

        def take(c):
            nonlocal best, cp
            dist = np.linalg.norm(q - c, axis=1)
            better = dist < best
            best = np.where(better, dist, best)
            cp = np.where(better[:, None], c, cp)

        def segment(A, B):
            A, B = np.asarray(A, float), np.asarray(B, float)
            AB = B - A
            t = np.clip(((q - A) @ AB) / max(float(AB @ AB), 1e-300), 0.0, 1.0)
            take(A[None, :] + t[:, None] * AB[None, :])

        segment((0.0, 0.0), (self.R_tip, 0.0))                       # flat face
        if self.a1 > 0:
            segment((self.R_tip, 0.0), (self.R_body, self.a1))       # cone
        take(np.stack([np.full_like(rho, self.R_body), np.maximum(a, self.a1)], axis=1))  # body, upwards
        n2 = (q - cp) / np.maximum(best, 1e-300)[:, None]
        inside = (a >= 0) & (rho <= np.minimum(self.R_tip + a * self.tan_b, self.R_body))
        sd = np.where(inside, -best, best)
        n2 = np.where(inside[:, None], -n2, n2)
        if self.L_stub > 0:  # capsule around the axis from the exit down to L_stub
            da = a - np.clip(a, -self.L_stub, 0.0)
            dist = np.hypot(rho, da)
            sd_s = dist - self.r_stub
            ns = np.stack([rho, da], axis=1) / np.maximum(dist, 1e-300)[:, None]
            use = sd_s < sd
            sd = np.where(use, sd_s, sd)
            n2 = np.where(use[:, None], ns, n2)
        return sd, n2[:, 0], n2[:, 1]

    def gaps(self, x):
        """Gaps (sdf - radius) of the vertices the tip acts on (all non-exempt ones unless some are held back)."""
        ids, _, a, _, rho = self._local(x)
        if ids.size == 0:
            return np.zeros(0)
        return self._sdf(rho, a)[0] - self.radius

    def _gaps_normals(self, x):
        ids, _, a, radial, rho = self._local(x)
        if ids.size == 0:
            return ids, np.zeros(0), np.zeros((0, 3))
        sd, n_rho, n_a = self._sdf(rho, a)
        e_rho = radial / np.maximum(rho, 1e-300)[:, None]
        grad = n_rho[:, None] * e_rho - n_a[:, None] * self.d[None, :]  # d sdf / d x_vertex
        return ids, sd - self.radius, grad

    # ---------------------------------------------------------------- barrier

    def energy(self, x):
        g = self.gaps(x)
        if g.size == 0:
            return 0.0
        if np.any(g <= 0):
            return np.inf
        return self.kappa * float(np.sum(barrier(g, self.dhat)))

    def gradient_hessian(self, x):
        n = x.shape[0]
        G = np.zeros((n, 3))
        ids, g, grad = self._gaps_normals(x)
        sel = np.nonzero((g < self.dhat) & (g > 0))[0]
        if sel.size == 0:
            return G.ravel(), sp.csr_matrix((3 * n, 3 * n))
        act = ids[sel]
        f = (self.kappa * barrier_d1(g[sel], self.dhat))[:, None] * grad[sel]
        G[act] += f
        G[n - 1] -= f.sum(axis=0)  # the tip moves with the anchor
        B = (self.kappa * barrier_d2(g[sel], self.dhat))[:, None, None] * np.einsum("ni,nj->nij", grad[sel], grad[sel])
        anchor = np.full(act.size, n - 1)
        rows, cols, vals = [], [], []
        for a_, b_, sgn in ((act, act, 1.0), (anchor, anchor, 1.0), (act, anchor, -1.0), (anchor, act, -1.0)):
            rows.append((3 * a_[:, None, None] + np.arange(3)[None, :, None]).repeat(3, axis=2).ravel())
            cols.append((3 * b_[:, None, None] + np.arange(3)[None, None, :]).repeat(3, axis=1).ravel())
            vals.append((sgn * B).ravel())
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * n, 3 * n))
        return G.ravel(), H

    def step_size(self, x0, x1, max_iter=30):
        """Largest alpha in (0, 1] keeping every gap above shrink * its value at x0 (conservative advancement)."""
        ids = self._ids(x0.shape[0])
        if ids.size == 0:
            return 1.0
        g0 = self.gaps(x0)
        rel = (x1[ids] - x0[ids]) - (x1[-1] - x0[-1])[None, :]
        bound = np.linalg.norm(rel, axis=1)
        moving = (bound > 0) & (g0 - bound < self.dhat + self.shrink * np.abs(g0))  # can come near this step
        if not np.any(moving):
            return 1.0
        idx = np.nonzero(moving)[0]  # positions in ids
        target = self.shrink * g0[idx]
        t = np.zeros(idx.size)
        active = np.ones(idx.size, dtype=bool)
        for _ in range(max_iter):
            if not np.any(active):
                break
            ia = idx[active]
            va = ids[ia]
            ta = t[active]
            pv = x0[va] + ta[:, None] * (x1[va] - x0[va])
            pa = x0[-1][None, :] + ta[:, None] * (x1[-1] - x0[-1])[None, :]
            y = pv - pa
            yd = y @ self.d
            rho = np.linalg.norm(y - yd[:, None] * self.d[None, :], axis=1)
            g = self._sdf(rho, -yd)[0] - self.radius
            room = g - target[active]
            step = (1.0 - self.shrink) * room / bound[ia]
            done = (room <= 0) | (ta + step >= 1.0) | (step < 1e-9)
            t[active] = np.where(room <= 0, ta, np.minimum(ta + np.maximum(step, 0.0), 1.0))
            active[np.nonzero(active)[0][done]] = False
        hit = t < 1.0
        return float(np.min(t[hit])) if np.any(hit) else 1.0
