"""Active set: which deposited thread is dynamic and which is a static obstacle (M5).

A vertex becomes static when it is solid (chi above a threshold) or settled (the driver's conservative test:
held by an intact bed anchor, skin cooled below the bed freeze temperature, at rest for a while), nearly at
rest, and farther than `reach` from every dynamic vertex. Static vertices are prescribed at their current
positions: they stay in the contact mesh as obstacles but leave the Newton solve. The mask is recomputed every
step, so thread re-enters the dynamic set as soon as warm or moving material comes within reach, or it
reheats.

The cutoffs are checked as the design document prescribes: doubling `reach` must not change any metric
beyond its tolerance (one doubled rerun per cube condition).
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree


def static_vertices(x, v, chi, protected=None, chi_min=0.95, speed_max=1e-4, reach=1e-3, settled=None, movers=None):
    """movers: the vertices whose neighbourhood (within reach) must stay dynamic; by default every vertex that is
    not itself a candidate. The driver passes moving or hot thread, so cold thread resting nearby does not keep a
    settled vertex live (it stays dynamic itself if it is not a candidate)."""
    n = x.shape[0]
    solid = chi >= chi_min
    if settled is not None:
        solid = solid | settled
    candidate = solid & (np.linalg.norm(v, axis=1) <= speed_max)
    if protected is not None:
        candidate[protected] = False
    dynamic = ~candidate if movers is None else (np.asarray(movers, dtype=bool) & ~candidate)
    if protected is not None:
        dynamic[protected] = True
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
