"""Thread-thread contact for thick threads: vertex-segment barrier with thickness and conservative CCD.

Threads are tubes whose radius is many times their edge length, so contact is resolved between each
vertex and nearby segments of other parts of the thread (vertex-segment distances). Compared with
segment-segment distances this loses at most L^2 / (8 D) of separation where two edge interiors cross
(under 1 um for 0.05 mm edges on a 0.5 mm thread, but about 60 um for the 1 mm edges of the M1 coiling
case, three times dhat), and it removes the two failure modes that IPC Toolkit's edge-edge pairs showed
on stacked threads: parallel edge pairs mollified to zero force, and a non-repeatable improved set.
Refinement must therefore not split an edge whose midpoint lies inside another strand (`can_split`).

* Barrier: kappa * b(d - thickness) per vertex-segment pair, IPC's log barrier b(g) = -(g - dhat)^2 ln(g / dhat)
  for g < dhat. Gradients and Hessians come from JAX (exact), Hessians projected to PSD per pair.
* CCD: conservative advancement on the same pairs (the idea of additive CCD): distance cannot drop faster
  than the pair's relative displacement bound, so advancing by (1 - s) * gap / bound is always safe.
* Pairs closer than exclude_length along the same thread, measured on the current curve, are never in contact
  (the rod's own bending and stretching handle them). The default, pi/2 thickness + 2 edges, is a U-turn whose
  legs just touch plus two edges. Pairs within a further thickness of arc join only once separated, since on a
  folded-back hairpin the legs touch right at the boundary. Counting vertices instead
  would span less than a thickness on compressed thread, and insertion at the nozzle would shift the count.

The barrier and the CCD see exactly the same pairs, so they can never disagree.
"""
from __future__ import annotations

import math

import jax
import jax.numpy as jnp
import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

jax.config.update("jax_enable_x64", True)

PAD = 512


def _point_segment_distance(y):
    p, a, b = y[0:3], y[3:6], y[6:9]
    e = b - a
    t = jnp.clip(jnp.dot(p - a, e) / jnp.dot(e, e), 0.0, 1.0)
    return jnp.linalg.norm(p - (a + t * e))


def _pair_energy(y, thickness, dhat):
    g = _point_segment_distance(y) - thickness
    gs = jnp.where(g < dhat, jnp.maximum(g, 1e-300), dhat)  # safe argument outside the active range
    return jnp.where(g < dhat, -((gs - dhat) ** 2) * jnp.log(gs / dhat), 0.0)


_dist = jax.jit(jax.vmap(_point_segment_distance))
_pair_vgh = jax.jit(jax.vmap(lambda y, th, dh: (_pair_energy(y, th, dh), jax.grad(_pair_energy)(y, th, dh),
                                                jax.hessian(_pair_energy)(y, th, dh)), in_axes=(0, None, None)))
_pair_val = jax.jit(jax.vmap(_pair_energy, in_axes=(0, None, None)))

_DUMMY = np.array([0.0, 0.0, 10.0, 0.0, -1.0, 0.0, 0.0, 1.0, 0.0])  # far from contact: zero energy


def _padded(n):
    return max(PAD, ((n + PAD - 1) // PAD) * PAD)


def _pad_rows(y):
    n = y.shape[0]
    m = _padded(n)
    if m == n:
        return y
    out = np.empty((m, 9))
    out[:n] = y
    out[n:] = _DUMMY
    return out


class TubeContact:
    def __init__(self, thickness, dhat, kappa=1.0, exclude_arc=None):
        self.thickness = float(thickness)
        self.dhat = float(dhat)
        self.kappa = float(kappa)
        self.exclude_arc = exclude_arc
        self.gap_floor = 1e-4
        self.shrink = 0.1          # CCD lets a gap close to this fraction of itself per step
        self.candidates = None     # (m, 3) int: vertex, segment start, segment end
        self.exclude_count = 1
        self.inactive_tail = 0     # the last vertices (and segments among them) left out of contact, e.g. the
                                   # clamped edge at the nozzle when the nozzle collider stands in for it
        self._n = 0
        self._thread = None

    # ---------------------------------------------------------------- topology

    def set_topology(self, x_rest, thread_id=None, edge_len=None):
        n = x_rest.shape[0]
        self._n = n
        self._thread = np.zeros(n, dtype=int) if thread_id is None else np.asarray(thread_id)
        same = self._thread[:-1] == self._thread[1:]
        self._seg_ok = np.concatenate([same, [False]])  # segment i -> i+1 exists
        if edge_len is None:
            edge_len = float(np.median(np.linalg.norm(np.diff(x_rest, axis=0)[same], axis=1)))
        self.edge_len = edge_len
        arc = self.exclude_arc if self.exclude_arc is not None else math.pi * 0.5 * self.thickness + 2 * edge_len
        self.exclude_length = arc  # thread closer than this along the (current) curve is never in contact
        self.exclude_count = max(1, int(math.ceil(arc / edge_len)))
        self.candidates = None

    # ---------------------------------------------------------------- candidates

    def build_candidates(self, x0, x1=None):
        """Vertex-segment pairs that could be within thickness + dhat anywhere on the sweep x0 -> x1."""
        n = x0.shape[0]
        if n != self._n:
            raise ValueError("topology changed: call set_topology first")
        disp = 0.0 if x1 is None else float(np.max(np.linalg.norm(x1 - x0, axis=1)))
        seg_max = float(np.max(np.linalg.norm(np.diff(x0, axis=0), axis=1))) if n > 1 else 0.0
        reach = self.thickness + self.dhat + 2.0 * disp + seg_max
        pairs = cKDTree(x0).query_pairs(reach, output_type="ndarray")
        if pairs.size == 0:
            self.candidates = np.zeros((0, 3), dtype=int)
            return self.candidates
        i, j = pairs[:, 0], pairs[:, 1]
        # neighbours along the thread are excluded by arc length on the current curve, not by vertex count: on
        # compressed thread a fixed count spans less than a thickness, and insertion would shift it
        seg_len = np.where(self._seg_ok[:-1], np.linalg.norm(np.diff(x0, axis=0), axis=1), 0.0)
        S = np.concatenate([[0.0], np.cumsum(seg_len)])
        L = self.exclude_length
        cands = []
        # vertex i against the segments that start or end at j, and vertex j against those at i
        for v, w in ((i, j), (j, i)):
            for s in (w - 1, w):
                ok = (s >= 0) & (s < n - 1)
                vv, ss = v[ok], s[ok]
                ok2 = self._seg_ok[ss]
                vv, ss = vv[ok2], ss[ok2]
                far = (np.minimum(np.abs(S[vv] - S[ss]), np.abs(S[vv] - S[ss + 1])) > L) \
                    & (np.minimum(np.abs(vv - ss), np.abs(vv - ss - 1)) > 1)
                far |= self._thread[vv] != self._thread[ss]
                cands.append(np.stack([vv[far], ss[far], ss[far] + 1], axis=1))
        c = np.unique(np.concatenate(cands), axis=0) if cands else np.zeros((0, 3), dtype=int)
        if self.inactive_tail and len(c):
            first = n - self.inactive_tail
            c = c[(c[:, 0] < first) & (c[:, 1] < first)]
        if len(c):
            # pairs just past the exclusion length (within a thickness of arc) join only once separated: on a
            # hairpin the legs touch right at the boundary, and while excluded they may overlap slightly; as
            # stretching moves the pair across the boundary it would otherwise enter already inside the barrier.
            # Once in, the barrier keeps it separated, so it stays in.
            v, sg = c[:, 0], c[:, 1]
            arc = np.minimum(np.abs(S[v] - S[sg]), np.abs(S[v] - S[sg + 1]))
            probation = (self._thread[v] == self._thread[sg]) & (arc <= L + self.thickness)
            if np.any(probation):
                idx = np.nonzero(probation)[0]
                g = self.distances(x0, c[idx]) - self.thickness
                keep = np.ones(len(c), dtype=bool)
                keep[idx[g <= 10.0 * self.gap_floor * self.dhat]] = False  # clear of the energy's floor
                c = c[keep]
        self.candidates = c
        return c

    def clearance(self, x, point, segment):
        """Smallest gap (distance - thickness) from `point`, a point on `segment` (index of its first vertex),
        to the segments outside that segment's exclusion window; inf when none is within reach.

        Used before refinement: vertex-segment pairs do not see two segment interiors that cross closer than
        the thickness (by up to L^2 / (8 D) for edges of length L), so a vertex inserted at an edge midpoint
        can land inside another strand, and a step that starts there has no admissible point."""
        n = x.shape[0]
        thread = self._thread if (self._thread is not None and len(self._thread) == n) else np.zeros(n, dtype=int)
        seg_max = float(np.max(np.linalg.norm(np.diff(x, axis=0), axis=1))) if n > 1 else 0.0
        reach = self.thickness + self.dhat + seg_max
        near = np.nonzero(np.linalg.norm(x - point, axis=1) < reach)[0]
        s = np.unique(np.concatenate([near - 1, near]))
        s = s[(s >= 0) & (s < n - 1)]
        s = s[(thread[s] == thread[s + 1]) & ((np.abs(s - segment) > self.exclude_count) | (thread[s] != thread[segment]))]
        if s.size == 0:
            return math.inf
        a, b = x[s], x[s + 1]
        e = b - a
        t = np.clip(np.sum((point - a) * e, axis=1) / np.maximum(np.sum(e * e, axis=1), 1e-300), 0.0, 1.0)
        d = np.linalg.norm(point - (a + t[:, None] * e), axis=1)
        return float(d.min() - self.thickness)

    def can_split(self, x, j):
        """Whether a vertex at the midpoint of edge j would start clear of the barrier range of other strands."""
        return self.clearance(x, 0.5 * (x[j] + x[j + 1]), j) > self.dhat

    def _y(self, x, c):
        return np.concatenate([x[c[:, 0]], x[c[:, 1]], x[c[:, 2]]], axis=1)

    def distances(self, x, c=None):
        c = self.candidates if c is None else c
        if c is None:
            c = self.build_candidates(x)
        if len(c) == 0:
            return np.zeros(0)
        y = self._y(x, c)
        return np.asarray(_dist(_pad_rows(y)))[: len(c)]

    def collisions(self, x):
        """Candidate pairs currently inside the barrier range."""
        if self.candidates is None:
            self.build_candidates(x)
        if len(self.candidates) == 0:
            return self.candidates
        d = self.distances(x)
        return self.candidates[d - self.thickness < self.dhat]

    # ---------------------------------------------------------------- potential

    def energy(self, x, col=None):
        col = self.collisions(x) if col is None else col
        if len(col) == 0:
            return 0.0
        y = self._y(x, col)
        d = self.distances(x, col)
        if np.min(d) - self.thickness < self.gap_floor * self.dhat:
            return math.inf  # rejected by the line search
        return self.kappa * float(np.sum(np.asarray(_pair_val(_pad_rows(y), self.thickness, self.dhat))[: len(col)]))

    def gradient_hessian(self, x, col=None):
        n = x.shape[0]
        col = self.collisions(x) if col is None else col
        if len(col) == 0:
            return np.zeros(3 * n), sp.csr_matrix((3 * n, 3 * n)), 0
        y = self._y(x, col)
        _, g, h = _pair_vgh(_pad_rows(y), self.thickness, self.dhat)
        m = len(col)
        g = self.kappa * np.asarray(g)[:m]
        h = np.asarray(h)[:m]
        w, V = np.linalg.eigh(h)
        h = self.kappa * np.einsum("nij,nj,nkj->nik", V, np.maximum(w, 0.0), V)
        dofs = (3 * col[:, :, None] + np.arange(3)[None, None, :]).reshape(m, 9)
        G = np.bincount(dofs.ravel(), g.ravel(), minlength=3 * n)
        rows = np.repeat(dofs, 9, axis=1).ravel()
        cols = np.tile(dofs, (1, 9)).ravel()
        H = sp.csr_matrix((h.ravel(), (rows, cols)), shape=(3 * n, 3 * n))
        return G, H, m

    # ---------------------------------------------------------------- CCD

    def step_size(self, x0, x1, max_iter=60):
        """Largest alpha in (0, 1] such that no candidate pair's gap drops below shrink * its current gap."""
        c = self.candidates
        if c is None or len(c) == 0:
            return 1.0
        dx = x1 - x0
        dp = np.linalg.norm(dx[c[:, 0]], axis=1)
        dseg = np.maximum(np.linalg.norm(dx[c[:, 1]], axis=1), np.linalg.norm(dx[c[:, 2]], axis=1))
        bound = dp + dseg  # the distance changes at most this much over the whole step
        g0 = self.distances(x0, c) - self.thickness
        moving = bound > 0
        if not np.any(moving):
            return 1.0
        c, g0, bound = c[moving], g0[moving], bound[moving]
        t = np.zeros(len(c))
        target = self.shrink * g0
        active = np.ones(len(c), dtype=bool)
        for _ in range(max_iter):
            if not np.any(active):
                break
            ca = c[active]
            ta = t[active]
            p = x0[ca[:, 0]] + ta[:, None] * dx[ca[:, 0]]
            a = x0[ca[:, 1]] + ta[:, None] * dx[ca[:, 1]]
            b = x0[ca[:, 2]] + ta[:, None] * dx[ca[:, 2]]
            y = np.concatenate([p, a, b], axis=1)
            g = np.asarray(_dist(_pad_rows(y)))[: len(ca)] - self.thickness
            room = g - target[active]
            step = (1.0 - self.shrink) * room / bound[active]
            done = (room <= 0) | (ta + step >= 1.0) | (step < 1e-9)
            t_new = np.where(room <= 0, ta, np.minimum(ta + np.maximum(step, 0.0), 1.0))
            t[active] = t_new
            idx = np.nonzero(active)[0]
            active[idx[done]] = False
        hit = t < 1.0
        return float(np.min(t[hit])) if np.any(hit) else 1.0

    # ---------------------------------------------------------------- diagnostics and helpers

    def min_gap(self, x, col=None):
        if self.candidates is None:
            self.build_candidates(x)
        d = self.distances(x)
        return float(np.min(d) - self.thickness) if d.size else math.inf

    def min_distance(self, x):
        c = self.build_candidates(x)
        d = self.distances(x, c)
        return float(np.min(d)) if d.size else math.inf

    def near_contact(self, x, margin=None):
        margin = 4.0 * self.dhat if margin is None else margin
        pairs = cKDTree(x).query_pairs(self.thickness + margin, output_type="ndarray")
        mask = np.zeros(x.shape[0], dtype=bool)
        if pairs.size:
            far = np.abs(pairs[:, 0] - pairs[:, 1]) > 2 * self.exclude_count
            mask[pairs[far].ravel()] = True
        return mask

    def kappa_for_load(self, load, gap_fraction=0.5, pairs=1):
        """Stiffness at which `pairs` pairs at gap = gap_fraction * dhat carry `load` newtons."""
        g = gap_fraction * self.dhat
        d1 = -2.0 * (g - self.dhat) * math.log(g / self.dhat) - (g - self.dhat) ** 2 / g
        return float(load / (pairs * abs(d1)))
