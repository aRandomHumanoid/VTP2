"""Scalar log barrier of IPC (Li et al. 2020), used for plane contact."""
from __future__ import annotations

import numpy as np


def barrier(d, dhat):
    """b(d) = -(d - dhat)^2 ln(d / dhat) for 0 < d < dhat, else 0."""
    d = np.asarray(d, dtype=float)
    out = np.zeros_like(d)
    m = d < dhat
    dm = d[m]
    out[m] = -((dm - dhat) ** 2) * np.log(dm / dhat)
    return out


def barrier_d1(d, dhat):
    d = np.asarray(d, dtype=float)
    out = np.zeros_like(d)
    m = d < dhat
    dm = d[m]
    out[m] = -2.0 * (dm - dhat) * np.log(dm / dhat) - (dm - dhat) ** 2 / dm
    return out


def barrier_d2(d, dhat):
    d = np.asarray(d, dtype=float)
    out = np.zeros_like(d)
    m = d < dhat
    dm = d[m]
    out[m] = -2.0 * np.log(dm / dhat) - 4.0 * (dm - dhat) / dm + (dm - dhat) ** 2 / dm**2
    return out


# smoothed Coulomb friction mollifier of IPC: f0 (potential), f1 = f0' (force magnitude factor)

def f0(y, eps):
    y = np.asarray(y, dtype=float)
    return np.where(y < eps, -(y**3) / (3 * eps**2) + y**2 / eps + eps / 3.0, y)


def f1(y, eps):
    y = np.asarray(y, dtype=float)
    return np.where(y < eps, -(y**2) / eps**2 + 2 * y / eps, 1.0)


def f1_over_y(y, eps):
    y = np.asarray(y, dtype=float)
    return np.where(y < eps, -y / eps**2 + 2.0 / eps, 1.0 / np.maximum(y, 1e-300))


def f1_prime(y, eps):
    y = np.asarray(y, dtype=float)
    return np.where(y < eps, -2 * y / eps**2 + 2.0 / eps, 0.0)
