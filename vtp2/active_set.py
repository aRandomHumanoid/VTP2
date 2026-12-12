"""Active set: which deposited thread is dynamic and which is a static obstacle (M5).

A vertex becomes static when it is solid (chi above a threshold), nearly at rest, and farther than `reach`
from every dynamic vertex. Static vertices are prescribed at their current positions: they stay in the
contact mesh as obstacles but leave the Newton solve. The mask is recomputed every step, so thread
re-enters the dynamic set as soon as warm or moving material comes within reach, or it reheats.

The cutoffs are checked as the design document prescribes: doubling `reach` must not change any metric
beyond its tolerance (one doubled rerun per cube condition).
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree


def static_vertices(x, v, chi, protected=None, chi_min=0.95, speed_max=1e-4, reach=1e-3):
    n = x.shape[0]
    candidate = (chi >= chi_min) & (np.linalg.norm(v, axis=1) <= speed_max)
    if protected is not None:
        candidate[protected] = False
    dynamic = ~candidate
    if not np.any(candidate):
        return candidate
    if np.any(dynamic):
        d, _ = cKDTree(x[dynamic]).query(x[candidate], k=1, distance_upper_bound=reach)
        far = ~np.isfinite(d)  # no dynamic vertex within reach
    else:
        far = np.ones(int(candidate.sum()), dtype=bool)
    mask = np.zeros(n, dtype=bool)
    mask[np.nonzero(candidate)[0][far]] = True
    return mask


def prescribed_for_static(rod, mask):
    """DOFs and values that hold static vertices (and edges between two static vertices) in place."""
    idx = np.nonzero(mask)[0]
    edges = np.nonzero(mask[:-1] & mask[1:])[0]
    dofs = np.concatenate([rod.position_dofs(idx), rod.twist_dofs(edges)])
    vals = np.concatenate([rod.x[idx].ravel(), rod.theta[edges]])
    return dofs, vals
