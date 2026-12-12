"""Thread-thread contact through IPC Toolkit: barrier with thickness and additive CCD.

The rod is a codimensional edge mesh. Contact acts between centerlines kept at least
`thickness` apart (r_a + r_b). Pairs closer than `exclude_arc` along the same thread never
touch physically (the rod's own bending handles them), so a collision filter removes them.

Per Newton iteration, one candidate set built from the swept boxes of the step serves
collision detection and the line search, as IPC codes do.
"""
from __future__ import annotations

import math

import ipctk
import numpy as np

COLLISION_SET = ipctk.NormalCollisions.CollisionSetType.IMPROVED_MAX_APPROX


class _OneThread:
    """IPC Toolkit 1.6.1 builds IMPROVED_MAX_APPROX collision sets with a thread race: identical calls give
    barrier energies 0.2% apart on 16 threads (exact on one). That breaks line searches and
    reproducibility, so collision building and barrier evaluation run on one thread; the broad phase and
    CCD stay parallel."""

    def __enter__(self):
        self.n = ipctk.get_num_threads()
        if self.n != 1:
            ipctk.set_num_threads(1)

    def __exit__(self, *exc):
        if self.n != 1:
            ipctk.set_num_threads(self.n)


class SelfContact:
    def __init__(self, thickness, dhat, kappa=1.0, exclude_arc=None):
        self.thickness = float(thickness)
        self.dhat = float(dhat)
        self.kappa = float(kappa)
        self.exclude_arc = exclude_arc  # arc length along a thread with no contact; default pi*r + 2 edges
        self.potential = ipctk.BarrierPotential(self.dhat, 1.0)
        self.ccd_method = ipctk.AdditiveCCD()
        self.gap_floor = 1e-4
        self.mesh = None
        self._key = None
        self.candidates = None

    # ---------------------------------------------------------------- topology

    def set_topology(self, x_rest, thread_id=None, edge_len=None):
        """(Re)build the collision mesh for a chain of vertices.

        thread_id: per-vertex thread label (vertices with different labels never share an edge).
        """
        n = x_rest.shape[0]
        if thread_id is None:
            thread_id = np.zeros(n, dtype=int)
        same = thread_id[:-1] == thread_id[1:]
        e0 = np.nonzero(same)[0]
        edges = np.column_stack([e0, e0 + 1]).astype(np.int32)
        if edge_len is None:
            edge_len = float(np.median(np.linalg.norm(np.diff(x_rest, axis=0)[same], axis=1)))
        arc = self.exclude_arc if self.exclude_arc is not None else math.pi * 0.5 * self.thickness + 2 * edge_len
        k = max(1, int(math.ceil(arc / edge_len)))
        # Exclude pairs closer than k along a thread with two block partitions offset by k: any pair with
        # |i - j| <= k shares a block in at least one of them. Pairs up to 2k - 1 apart may also be excluded.
        idx = np.arange(n)
        blocks_a = (idx // (2 * k)) * 4 + thread_id * (4 * (n // (2 * k) + 2))
        blocks_b = ((idx + k) // (2 * k)) * 4 + 1 + thread_id * (4 * (n // (2 * k) + 2))
        self.mesh = ipctk.CollisionMesh(np.asfortranarray(x_rest), np.asfortranarray(edges))
        self.mesh.can_collide = (ipctk.make_vertex_patches_filter(blocks_a.astype(np.int32))
                                 & ipctk.make_vertex_patches_filter(blocks_b.astype(np.int32)))
        self.exclude_count = k
        self.candidates = None

    # ---------------------------------------------------------------- candidates and collisions

    def build_candidates(self, x0, x1=None):
        c = ipctk.Candidates()
        infl = 0.5 * (self.thickness + self.dhat)
        if x1 is None:
            c.build(self.mesh, np.asfortranarray(x0), infl)
        else:
            c.build(self.mesh, np.asfortranarray(x0), np.asfortranarray(x1), infl)
        self.candidates = c
        return c

    def collisions(self, x):
        if self.candidates is None:
            self.build_candidates(x)
        col = ipctk.NormalCollisions()
        # The default IPC set mollifies parallel edge-edge pairs to zero force and adds no edge-vertex or
        # vertex-vertex pairs for them, so threads lying parallel in thick contact get no push-back at all.
        # IMPROVED_MAX_APPROX adds those pairs and restores a proper barrier for stacked, parallel strands.
        col.collision_set_type = COLLISION_SET
        with _OneThread():
            col.build(self.candidates, self.mesh, np.asfortranarray(x), self.dhat, self.thickness)
        return col

    # ---------------------------------------------------------------- stiffness

    def kappa_for_load(self, load, gap_fraction=0.5, pairs=1):
        """Stiffness at which `pairs` contact pairs at gap = gap_fraction * dhat carry `load` newtons."""
        d = self.thickness + gap_fraction * self.dhat
        f1 = ipctk.barrier_force_magnitude(d * d, ipctk.ClampedLogBarrier(), self.dhat, 1.0, self.thickness)
        return float(load / (pairs * max(f1, 1e-300)))

    # ---------------------------------------------------------------- potential

    def energy(self, x, col=None):
        col = self.collisions(x) if col is None else col
        if len(col) == 0:
            return 0.0
        X = np.asfortranarray(x)
        # guard: a configuration squeezed to a vanishing gap is rejected by the line search (the barrier
        # value there is finite in floating point but its derivatives have lost all precision)
        gap = math.sqrt(col.compute_minimum_distance(self.mesh, X)) - self.thickness
        if gap < self.gap_floor * self.dhat:
            return math.inf
        with _OneThread():
            return self.kappa * float(self.potential(col, self.mesh, X))

    def gradient_hessian(self, x, col=None):
        col = self.collisions(x) if col is None else col
        X = np.asfortranarray(x)
        with _OneThread():
            g = self.kappa * np.asarray(self.potential.gradient(col, self.mesh, X))
            try:
                H = self.potential.hessian(col, self.mesh, X, ipctk.PSDProjectionMethod.CLAMP)
            except RuntimeError:
                H = self.potential.hessian(col, self.mesh, X, ipctk.PSDProjectionMethod.ABS)
        return g, self.kappa * H.tocsr(), len(col)

    def near_contact(self, x, margin=None):
        """Per-vertex mask: within thickness + margin of a contact-eligible vertex of another segment."""
        from scipy.spatial import cKDTree
        margin = 4.0 * self.dhat if margin is None else margin
        pairs = cKDTree(x).query_pairs(self.thickness + margin, output_type="ndarray")
        mask = np.zeros(x.shape[0], dtype=bool)
        if pairs.size:
            far = np.abs(pairs[:, 0] - pairs[:, 1]) > 2 * self.exclude_count
            mask[pairs[far].ravel()] = True
        return mask

    def min_gap(self, x, col=None):
        """Smallest (distance - thickness) among the active collisions, or inf."""
        col = self.collisions(x) if col is None else col
        if len(col) == 0:
            return math.inf
        return math.sqrt(col.compute_minimum_distance(self.mesh, np.asfortranarray(x))) - self.thickness

    def step_size(self, x0, x1):
        """Collision-free fraction of the linear step x0 -> x1 (uses the current candidate set)."""
        return float(self.candidates.compute_collision_free_stepsize(
            self.mesh, np.asfortranarray(x0), np.asfortranarray(x1), self.thickness, self.ccd_method))

    def min_distance(self, x):
        """Smallest centerline distance among contact-eligible pairs within thickness + 0.5 * thickness."""
        c = ipctk.Candidates()
        c.build(self.mesh, np.asfortranarray(x), 0.75 * self.thickness)
        col = ipctk.NormalCollisions()
        col.collision_set_type = COLLISION_SET
        with _OneThread():
            col.build(c, self.mesh, np.asfortranarray(x), 0.5 * self.thickness, self.thickness)
        if len(col) == 0:
            return math.inf
        # IPC Toolkit returns a squared distance here
        return math.sqrt(col.compute_minimum_distance(self.mesh, np.asfortranarray(x)))
