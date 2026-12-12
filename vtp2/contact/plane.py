"""Contact of rod vertices with a horizontal plane (the bed, or a moving belt), with friction.

Distance d_i = z_i - z0 - r_i, barrier kappa * b(d_i). Friction is IPC's smoothed Coulomb friction with
the normal force lagged at the start of the step. The plane may translate in its own plane at a fixed
velocity (a conveyor belt), so the sliding displacement is measured relative to the belt.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .barrier import barrier, barrier_d1, barrier_d2, f0, f1_over_y, f1_prime


class PlaneContact:
    def __init__(self, z0=0.0, dhat=1e-5, kappa=1.0, mu=0.0, velocity=(0.0, 0.0), eps_v=1e-4):
        self.z0 = float(z0)
        self.dhat = float(dhat)
        self.kappa = float(kappa)
        self.mu = float(mu)
        self.velocity = np.asarray(velocity, dtype=float)  # belt velocity (vx, vy)
        self.eps_v = float(eps_v)  # friction mollifier speed: below it friction ramps from zero
        self.lam = None  # lagged normal force per vertex
        # tack: an attractive well A(d) = -k_adh (d_adh - d)^2 for d < d_adh on vertices in tack_mask
        self.tack_mask = None
        self.k_adh = 0.0
        self.d_adh = 0.0
        self.x_start = None
        self.h = None

    def distances(self, x, r):
        return x[:, 2] - self.z0 - r

    # ---------------------------------------------------------------- barrier

    def energy(self, x, r):
        d = self.distances(x, r)
        return (self.kappa * float(np.sum(barrier(d, self.dhat))) + self.friction_energy(x)
                + self._adhesion_energy(d))

    def _adhesion_active(self, d):
        if self.tack_mask is None or self.k_adh <= 0 or self.tack_mask.shape[0] != d.shape[0]:
            return None
        return self.tack_mask & (d < self.d_adh)

    def _adhesion_energy(self, d):
        m = self._adhesion_active(d)
        if m is None:
            return 0.0
        return -self.k_adh * float(np.sum((self.d_adh - d[m]) ** 2))

    def gradient_hessian(self, x, r):
        """Gradient (3n,) and sparse Hessian (3n x 3n) of barrier + friction."""
        n = x.shape[0]
        d = self.distances(x, r)
        g = np.zeros((n, 3))
        g[:, 2] = self.kappa * barrier_d1(d, self.dhat)
        m = self._adhesion_active(d)
        if m is not None:
            g[m, 2] += 2.0 * self.k_adh * (self.d_adh - d[m])  # concave well: its Hessian is projected to zero
        hz = self.kappa * barrier_d2(d, self.dhat)
        rows = [3 * np.arange(n) + 2]
        cols = [3 * np.arange(n) + 2]
        vals = [hz]
        if self.mu > 0 and self.lam is not None:
            gf, (fr, fc, fv) = self._friction_gradient_hessian(x)
            g += gf
            rows.append(fr)
            cols.append(fc)
            vals.append(fv)
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * n, 3 * n))
        return g.ravel(), H

    def step_size(self, x0, x1, r, shrink=0.1):
        """Largest alpha in (0, 1] keeping every distance above shrink * its current value."""
        d0 = self.distances(x0, r)
        dz = x1[:, 2] - x0[:, 2]
        m = dz < 0
        if not np.any(m):
            return 1.0
        alpha = (1.0 - shrink) * d0[m] / (-dz[m])
        return float(min(1.0, np.min(alpha)))

    # ---------------------------------------------------------------- friction

    def begin_step(self, x, r, h):
        """Lag the normal force and record the start position (call once per time step)."""
        d = self.distances(x, r)
        self.lam = -self.kappa * barrier_d1(d, self.dhat)  # >= 0 inside the barrier range
        self.x_start = x.copy()
        self.h = h

    def _slip(self, x):
        u = x[:, :2] - self.x_start[:, :2] - self.velocity[None, :] * self.h
        return u

    def friction_energy(self, x):
        if self.mu <= 0 or self.lam is None:
            return 0.0
        u = self._slip(x)
        y = np.linalg.norm(u, axis=1)
        return float(np.sum(self.mu * self.lam * f0(y, self.eps_v * self.h)))

    def _friction_gradient_hessian(self, x):
        n = x.shape[0]
        eps = self.eps_v * self.h
        u = self._slip(x)
        y = np.linalg.norm(u, axis=1)
        a = self.mu * self.lam
        fy = f1_over_y(y, eps)
        g = np.zeros((n, 3))
        g[:, :2] = (a * fy)[:, None] * u
        # Hessian in the plane: a [f1'(y) uu^T / y^2 + f1/y (I - uu^T / y^2)], positive semi-definite
        uh = np.where(y[:, None] > 0, u / np.maximum(y, 1e-300)[:, None], 0.0)
        fp = f1_prime(y, eps)
        H2 = (a * fp)[:, None, None] * np.einsum("ni,nj->nij", uh, uh)
        H2 += (a * fy)[:, None, None] * (np.eye(2)[None] - np.einsum("ni,nj->nij", uh, uh))
        base = 3 * np.arange(n)
        r_idx = np.stack([base, base, base + 1, base + 1], axis=1).ravel()
        c_idx = np.stack([base, base + 1, base, base + 1], axis=1).ravel()
        return g, (r_idx, c_idx, H2.reshape(n, 4).ravel())
