"""Vectorized frame utilities (NumPy) used outside the differentiated energy."""
from __future__ import annotations

import numpy as np


def unit_rows(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def edge_tangents(x):
    return unit_rows(np.diff(x, axis=0))


def parallel_transport_rows(v, t0, t1):
    """Row-wise minimal rotation of v from unit t0 to unit t1."""
    b = np.cross(t0, t1)
    c = np.sum(t0 * t1, axis=-1, keepdims=True)
    return v * c + np.cross(b, v) + b * np.sum(b * v, axis=-1, keepdims=True) / (1.0 + c)


def perpendicular(t):
    """A unit vector perpendicular to unit vector t."""
    trial = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    p = trial - np.dot(trial, t) * t
    return p / np.linalg.norm(p)


def orthonormalize(a1, t):
    a1 = a1 - np.sum(a1 * t, axis=-1, keepdims=True) * t
    return unit_rows(a1)


def init_reference_frames(x):
    """Space-parallel reference directors along the polyline (zero reference twist)."""
    t = edge_tangents(x)
    a1 = np.empty_like(t)
    a1[0] = perpendicular(t[0])
    for j in range(1, len(t)):
        a1[j] = parallel_transport_rows(a1[j - 1][None], t[j - 1][None], t[j][None])[0]
    return orthonormalize(a1, t), t


def advance_frames(a1_old, t_old, x_new):
    """Time-parallel transport of reference directors to the new tangents."""
    t_new = edge_tangents(x_new)
    return orthonormalize(parallel_transport_rows(a1_old, t_old, t_new), t_new), t_new
