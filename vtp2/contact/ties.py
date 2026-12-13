"""No-slip ties for a wetting viscous liquid: thread that touches another strand or the plate stays where it landed.

A liquid thread does not slide on what it lands on: it wets the plate and merges with the strands below.
Barrier contact alone lets the thread slide freely over the pile (strand-strand contact has no friction), and
Coulomb friction, a dry-solid law, lets it creep over the plate. A tie holds the full relative position
fixed at the moment of contact:

    pair tie   (i, j):  1/2 k |(x_i - x_j) - r_ij|^2,   r_ij = x_i - x_j when the tie formed
    anchor     (i):     1/2 k |x_i - p_i|^2,             p_i = x_i when it touched the plate (moves with a belt)

Unlike a distance spring (a weld bond), a tie resists sliding to first order, not just separation. The
energy is quadratic, so its Hessian is constant and positive semi-definite. Ties are elastic and permanent,
so the deposited pile behaves as a solid that the falling thread sticks to. That is right where the thread
lands, but a real liquid pile also slumps under its own weight: roughly rho g h^2 / (3 mu), about 3 mm/s for
a 5 mm pile of M1's silicone oil, comparable to how fast a coil column grows. Slumping is not modelled yet.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree


def _blocks(rows_v, cols_v, k, n):
    """Sparse 3n x 3n matrix with k_m * I3 at vertex blocks (rows_v[m], cols_v[m])."""
    r = (3 * rows_v[:, None] + np.arange(3)[None, :]).ravel()
    c = (3 * cols_v[:, None] + np.arange(3)[None, :]).ravel()
    v = np.repeat(k, 3)
    return sp.csr_matrix((v, (r, c)), shape=(3 * n, 3 * n))


class Ties:
    def __init__(self, k, exclude=8, spacing=2, z0=0.0, velocity=(0.0, 0.0)):
        self.k = float(k)               # N/m, per tie
        self.exclude = int(exclude)     # vertices closer than this along the thread never tie
        self.spacing = int(spacing)     # at most one pair tie per (spacing x spacing) block of vertex pairs
        self.z0 = float(z0)
        self.velocity = np.array([velocity[0], velocity[1], 0.0], dtype=float)
        self.i = np.zeros(0, dtype=int)
        self.j = np.zeros(0, dtype=int)
        self.r = np.zeros((0, 3))
        self.a = np.zeros(0, dtype=int)   # anchored vertices
        self.p = np.zeros((0, 3))         # anchor points

    def __len__(self):
        return self.i.size + self.a.size

    # ---------------------------------------------------------------- formation

    def detect_pairs(self, x, reach):
        """Tie vertex pairs closer than `reach` (centre to centre) that are more than `exclude` apart along
        the thread. Returns the number of new ties."""
        tree = cKDTree(x)
        pairs = tree.query_pairs(reach, output_type="ndarray")
        if pairs.size == 0:
            return 0
        lo, hi = pairs.min(axis=1), pairs.max(axis=1)
        ok = (hi - lo) > self.exclude
        lo, hi = lo[ok], hi[ok]
        if lo.size == 0:
            return 0
        s = self.spacing
        taken = set(zip((self.i // s).tolist(), (self.j // s).tolist()))
        d = np.linalg.norm(x[lo] - x[hi], axis=1)
        new_i, new_j = [], []
        for m in np.argsort(d):
            key = (int(lo[m]) // s, int(hi[m]) // s)
            if key in taken:
                continue
            taken.add(key)
            new_i.append(int(lo[m]))
            new_j.append(int(hi[m]))
        if not new_i:
            return 0
        ni, nj = np.array(new_i), np.array(new_j)
        self.i = np.concatenate([self.i, ni])
        self.j = np.concatenate([self.j, nj])
        self.r = np.concatenate([self.r, x[ni] - x[nj]])
        return len(new_i)

    def detect_anchors(self, x, radius, gap, eligible=None):
        """Anchor vertices whose surface is within `gap` of the plate. Returns the number of new anchors."""
        touch = x[:, 2] - radius - self.z0 < gap
        if eligible is not None:
            touch &= eligible
        touch[self.a] = False
        idx = np.nonzero(touch)[0]
        if idx.size:
            self.a = np.concatenate([self.a, idx])
            self.p = np.concatenate([self.p, x[idx]])
        return int(idx.size)

    def advance(self, h):
        """Move anchors with the plate (a belt) over one step."""
        if self.a.size and np.any(self.velocity):
            self.p = self.p + h * self.velocity

    # ---------------------------------------------------------------- mechanics

    def energy(self, x):
        e = 0.0
        if self.i.size:
            e += 0.5 * self.k * float(np.sum(((x[self.i] - x[self.j]) - self.r) ** 2))
        if self.a.size:
            e += 0.5 * self.k * float(np.sum((x[self.a] - self.p) ** 2))
        return e

    def gradient_hessian(self, x):
        n = x.shape[0]
        g = np.zeros((n, 3))
        H = sp.csr_matrix((3 * n, 3 * n))
        if self.i.size:
            f = self.k * ((x[self.i] - x[self.j]) - self.r)
            np.add.at(g, self.i, f)
            np.add.at(g, self.j, -f)
            kk = np.full(self.i.size, self.k)
            H = H + _blocks(self.i, self.i, kk, n) + _blocks(self.j, self.j, kk, n) \
                - _blocks(self.i, self.j, kk, n) - _blocks(self.j, self.i, kk, n)
        if self.a.size:
            np.add.at(g, self.a, self.k * (x[self.a] - self.p))
            H = H + _blocks(self.a, self.a, np.full(self.a.size, self.k), n)
        return g.ravel(), H

    # ---------------------------------------------------------------- index maintenance

    def remap_split(self, j_edge):
        """After Rod.split_edge(j): vertex indices > j shift up by one (the new vertex has no ties)."""
        self.i = np.where(self.i > j_edge, self.i + 1, self.i)
        self.j = np.where(self.j > j_edge, self.j + 1, self.j)
        self.a = np.where(self.a > j_edge, self.a + 1, self.a)

    def remap_merge(self, i):
        """After Rod.merge_vertex(i): ties on vertex i are dropped (their reference offsets belonged to it);
        indices above i shift down by one."""
        keep = (self.i != i) & (self.j != i)
        self.i, self.j, self.r = self.i[keep], self.j[keep], self.r[keep]
        self.i = np.where(self.i > i, self.i - 1, self.i)
        self.j = np.where(self.j > i, self.j - 1, self.j)
        keep = self.a != i
        self.a, self.p = self.a[keep], self.p[keep]
        self.a = np.where(self.a > i, self.a - 1, self.a)

    def remap_insert_before_last(self, n_old):
        """After Rod.insert_before_last on a rod of n_old vertices: the old last vertex moves up by one."""
        last = n_old - 1
        self.i = np.where(self.i == last, last + 1, self.i)
        self.j = np.where(self.j == last, last + 1, self.j)
        self.a = np.where(self.a == last, last + 1, self.a)
