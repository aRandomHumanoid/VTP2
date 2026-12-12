"""Welds between touching strands: formation, neck growth by viscous sintering, and bond mechanics.

A weld forms when two contact-eligible vertices of different thread segments are within contact range
and both skins are above the welding temperature. Its neck radius y grows by the Pokluda model
(the corrected Frenkel model that Bellehumeur applied to FFF filaments):

    d theta / dt = Gamma / (a mu) * 2^(-5/3) cos(theta) sin(theta) (2 - cos theta)^(1/3)
                   / ((1 - cos theta) (1 + cos theta)^(1/3)),     y = a sin(theta),

with a the thread radius, Gamma the surface tension and mu the local viscosity. For small theta this
gives theta^2 = Gamma t / (a mu). The weld then acts as a bond spring whose stiffness follows the
neck area and the current solid modulus, and as the heat-conduction area between the strands.
Welds are permanent (weld failure is only switched on for virtual peel tests).
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree


def pokluda_rate(theta, gamma, a, mu):
    c, s = np.cos(theta), np.sin(theta)
    num = 2.0 ** (-5.0 / 3.0) * c * s * (2.0 - c) ** (1.0 / 3.0)
    den = (1.0 - c) * (1.0 + c) ** (1.0 / 3.0)
    return gamma / (a * mu) * num / np.maximum(den, 1e-300)


class Welds:
    def __init__(self, exclude=16, theta0=1e-3, k_scale=1.0):
        self.i = np.zeros(0, dtype=int)
        self.j = np.zeros(0, dtype=int)
        self.L0 = np.zeros(0)
        self.theta = np.zeros(0)
        self.a = np.zeros(0)
        self.k = np.zeros(0)
        self.exclude = int(exclude)
        self.theta0 = float(theta0)
        self.k_scale = float(k_scale)

    def __len__(self):
        return self.i.size

    @property
    def neck_radius(self):
        return self.a * np.sin(self.theta)

    @property
    def neck_area(self):
        return math.pi * self.neck_radius**2

    # ---------------------------------------------------------------- formation and growth

    def detect(self, x, T_skin, T_weld, radius, dhat, eligible=None):
        """Create welds between hot vertex pairs in contact range. Returns the number created."""
        hot = T_skin >= T_weld
        if eligible is not None:
            hot &= eligible
        idx = np.nonzero(hot)[0]
        if idx.size < 2:
            return 0
        reach = 2.0 * float(np.max(radius[idx])) + 2.0 * dhat
        tree = cKDTree(x[idx])
        pairs = tree.query_pairs(reach, output_type="ndarray")
        if pairs.size == 0:
            return 0
        a, b = idx[pairs[:, 0]], idx[pairs[:, 1]]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        ok = (hi - lo) > self.exclude
        d = np.linalg.norm(x[lo] - x[hi], axis=1)
        ok &= d <= radius[lo] + radius[hi] + 2.0 * dhat
        lo, hi, d = lo[ok], hi[ok], d[ok]
        if lo.size == 0:
            return 0
        existing = set(zip(self.i.tolist(), self.j.tolist()))
        # one weld per touching neighbourhood: skip a pair if a weld already joins vertices within
        # `spacing` of both ends (adjacent vertex pairs of one crossing share a neck)
        spacing = max(1, self.exclude // 4)
        near = {}
        for a_, b_ in existing:
            near.setdefault(a_ // spacing, set()).add(b_ // spacing)
        new = []
        for p, q, dd in sorted(zip(lo, hi, d), key=lambda t: t[2]):
            key_p, key_q = int(p) // spacing, int(q) // spacing
            if (int(p), int(q)) in existing or key_q in near.get(key_p, ()):
                continue
            new.append((p, q, dd))
            near.setdefault(key_p, set()).add(key_q)
        if not new:
            return 0
        p, q, dd = map(np.array, zip(*new))
        self.i = np.concatenate([self.i, p.astype(int)])
        self.j = np.concatenate([self.j, q.astype(int)])
        self.L0 = np.concatenate([self.L0, dd])
        self.theta = np.concatenate([self.theta, np.full(len(new), self.theta0)])
        self.a = np.concatenate([self.a, 0.5 * (radius[p] + radius[q])])
        self.k = np.concatenate([self.k, np.zeros(len(new))])
        return len(new)

    def grow(self, h, gamma, mu_pair, substeps=10):
        """Advance neck angles with the Pokluda model; mu_pair: viscosity at each weld (Pa s)."""
        if len(self) == 0:
            return
        th = self.theta.copy()
        dt = h / substeps
        for _ in range(substeps):  # RK2 per substep; the rate is singular only at theta = 0
            k1 = pokluda_rate(th, gamma, self.a, mu_pair)
            k2 = pokluda_rate(np.minimum(th + 0.5 * dt * k1, 0.5 * math.pi), gamma, self.a, mu_pair)
            th = np.minimum(th + dt * k2, 0.5 * math.pi)
        self.theta = th

    def set_stiffness(self, modulus_pair):
        """Bond stiffness E A_neck / L0 from the neck area and the local modulus (Pa)."""
        if len(self):
            self.k = self.k_scale * modulus_pair * self.neck_area / np.maximum(self.L0, 1e-12)

    # ---------------------------------------------------------------- bond mechanics

    def energy(self, x):
        if len(self) == 0:
            return 0.0
        d = np.linalg.norm(x[self.i] - x[self.j], axis=1)
        return 0.5 * float(np.sum(self.k * (d - self.L0) ** 2))

    def gradient_hessian(self, x):
        n = x.shape[0]
        g = np.zeros((n, 3))
        if len(self) == 0:
            return g.ravel(), sp.csr_matrix((3 * n, 3 * n))
        e = x[self.i] - x[self.j]
        d = np.linalg.norm(e, axis=1)
        u = e / np.maximum(d, 1e-300)[:, None]
        f = (self.k * (d - self.L0))[:, None] * u
        np.add.at(g, self.i, f)
        np.add.at(g, self.j, -f)
        # Hessian of 1/2 k (d - L0)^2, projected to PSD: k uu^T + k max(0, 1 - L0/d)(I - uu^T)
        uu = np.einsum("ni,nj->nij", u, u)
        coef = np.maximum(0.0, 1.0 - self.L0 / np.maximum(d, 1e-300))
        Hb = self.k[:, None, None] * (uu + coef[:, None, None] * (np.eye(3)[None] - uu))
        blocks = [(self.i, self.i, Hb), (self.j, self.j, Hb), (self.i, self.j, -Hb), (self.j, self.i, -Hb)]
        rows, cols, vals = [], [], []
        for a, b, Hk in blocks:
            r = (3 * a[:, None, None] + np.arange(3)[None, :, None]).repeat(3, axis=2)
            c = (3 * b[:, None, None] + np.arange(3)[None, None, :]).repeat(3, axis=1)
            rows.append(r.ravel())
            cols.append(c.ravel())
            vals.append(Hk.ravel())
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * n, 3 * n))
        return g.ravel(), H

    # ---------------------------------------------------------------- index maintenance

    def remap_split(self, j_edge):
        """After Rod.split_edge(j): vertex indices > j shift up by one."""
        self.i = np.where(self.i > j_edge, self.i + 1, self.i)
        self.j = np.where(self.j > j_edge, self.j + 1, self.j)

    def remap_merge(self, i):
        """After Rod.merge_vertex(i): welds on vertex i move to i-1; indices above i shift down by one."""
        self.i = np.where(self.i == i, i - 1, self.i)
        self.j = np.where(self.j == i, i - 1, self.j)
        self.i = np.where(self.i > i, self.i - 1, self.i)
        self.j = np.where(self.j > i, self.j - 1, self.j)
        keep = self.i != self.j
        for name in ("i", "j", "L0", "theta", "a", "k"):
            setattr(self, name, getattr(self, name)[keep])

    def remap_insert_before_last(self, n_old):
        """After Rod.insert_before_last on a rod of n_old vertices: the old last vertex moves up by one."""
        last = n_old - 1
        self.i = np.where(self.i == last, last + 1, self.i)
        self.j = np.where(self.j == last, last + 1, self.j)

    def contacts(self):
        """(i, j, neck area) triples for contact heat conduction."""
        return list(zip(self.i.tolist(), self.j.tolist(), self.neck_area.tolist()))
