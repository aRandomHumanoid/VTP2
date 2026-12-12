"""Initial barrier stiffness from IPC Toolkit's gradient-balance rule."""
from __future__ import annotations

import ipctk
import numpy as np


def initial_kappa(rod, dhat, thickness=0.0):
    """IPC's initial barrier stiffness for a scene with no active contacts yet.

    With zero barrier gradient, IPC Toolkit returns its mass- and size-based minimum stiffness.
    Returns (kappa, kappa_max).
    """
    x = rod.x
    bbox = float(np.linalg.norm(x.max(axis=0) - x.min(axis=0)))
    _, g, _ = rod.elastic(rod.q(), psd=False)
    ge = np.asarray(g[: 3 * rod.n], dtype=float)
    gb = np.zeros_like(ge)
    kappa, kmax = ipctk.initial_barrier_stiffness(bbox, ipctk.ClampedLogBarrier(), dhat, float(np.mean(rod.mass)),
                                                  ge, gb, dmin=thickness)
    return float(kappa), float(kmax)
