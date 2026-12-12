"""Rod element energies (Discrete Elastic Rods) with exact derivatives from JAX.

Two element types:

* stretch, one per edge: local DOFs (x_j, x_{j+1}), 6 values;
* bend-twist, one per interior vertex i: local DOFs (x_{i-1}, x_i, x_{i+1}, theta_{i-1}, theta_i), 11 values.

Every element carries M "modes". Each mode k has its own stiffness and its own rest strain,
so the elastic energy is sum_k 1/2 G_k (s - s_bar_k)^2. M = 1 with a fixed rest strain is an
elastic rod; Maxwell modes (M2) reuse the same code with rest strains that relax over time.

Reference frames follow Bergou et al. 2008/2010: each edge keeps a reference director a1 that
is parallel-transported in time from the start of the step to the current tangent. The transport
is part of the energy, so JAX differentiates through it and gradients and Hessians are exact.
"""
from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)

PAD = 256  # element arrays are padded to a multiple of this to avoid recompiling as rods grow


def parallel_transport(v, t0, t1):
    """Rotate v by the minimal rotation taking unit vector t0 to unit vector t1."""
    b = jnp.cross(t0, t1)
    c = jnp.dot(t0, t1)
    return v * c + jnp.cross(b, v) + b * jnp.dot(b, v) / (1.0 + c)


def _unit(v):
    return v / jnp.linalg.norm(v)


# --------------------------------------------------------------------------- strains

def stretch_strain(y, ebar):
    """Axial strain of one edge: |e| / e_bar - 1. y = (x0, x1)."""
    return jnp.linalg.norm(y[3:6] - y[0:3]) / ebar - 1.0


def bend_twist_strains(y, a1o, to, refo):
    """Material curvatures (k1, k2) and integrated twist m at one interior vertex.

    y   = (x_{i-1}, x_i, x_{i+1}, theta_{i-1}, theta_i)
    a1o = reference directors of the two edges at the start of the step, shape (2, 3)
    to  = tangents of the two edges at the start of the step, shape (2, 3)
    refo = reference twist at the start of the step (keeps the twist continuous past +-pi)
    """
    x0, x1, x2 = y[0:3], y[3:6], y[6:9]
    th0, th1 = y[9], y[10]
    t0 = _unit(x1 - x0)
    t1 = _unit(x2 - x1)
    A0 = parallel_transport(a1o[0], to[0], t0)
    A1 = parallel_transport(a1o[1], to[1], t1)
    B0 = jnp.cross(t0, A0)
    B1 = jnp.cross(t1, A1)
    c0, s0 = jnp.cos(th0), jnp.sin(th0)
    c1, s1 = jnp.cos(th1), jnp.sin(th1)
    m1_0 = c0 * A0 + s0 * B0
    m2_0 = -s0 * A0 + c0 * B0
    m1_1 = c1 * A1 + s1 * B1
    m2_1 = -s1 * A1 + c1 * B1
    kb = 2.0 * jnp.cross(t0, t1) / (1.0 + jnp.dot(t0, t1))
    k1 = 0.5 * jnp.dot(m2_0 + m2_1, kb)
    k2 = -0.5 * jnp.dot(m1_0 + m1_1, kb)
    # reference twist: angle from the space-parallel transport of A0 to A1, about t1
    u = parallel_transport(A0, t0, t1)
    raw = jnp.arctan2(jnp.dot(t1, jnp.cross(u, A1)), jnp.dot(u, A1))
    ref = raw + jax.lax.stop_gradient(2.0 * jnp.pi * jnp.round((refo - raw) / (2.0 * jnp.pi)))
    m = th1 - th0 + ref
    return k1, k2, m, ref


# --------------------------------------------------------------------------- energies

COLLAPSE_MIN = 0.1    # edges may not shrink below this fraction of their rest length
COLLAPSE_RANGE = 0.1  # the collapse barrier acts within this fraction above the minimum


def stretch_energy(y, ebar, ks, epsbar):
    """sum_k 1/2 ks_k (eps - epsbar_k)^2 * ebar, plus a barrier against edge collapse.

    The collapse barrier (IPC log form) acts only below 20% of the rest length, a compression no thread
    reaches physically; it keeps every edge longer than 10% of its rest length so frames stay defined.
    """
    eps = stretch_strain(y, ebar)
    elastic = 0.5 * ebar * jnp.sum(ks * (eps - epsbar) ** 2)
    length = (1.0 + eps) * ebar
    dh = COLLAPSE_RANGE * ebar
    g = length - COLLAPSE_MIN * ebar
    gs = jnp.clip(g, 1e-30 * ebar, dh)
    kappa = jnp.sum(jnp.abs(ks)) / ebar
    collapse = jnp.where(g < dh, -kappa * (gs - dh) ** 2 * jnp.log(gs / dh), 0.0)
    return elastic + collapse


def bend_twist_energy(y, a1o, to, refo, ell, EI, kbar, GJ, mbar):
    """sum_k [EI_k |kappa - kbar_k|^2 + GJ_k (m - mbar_k)^2] / (2 ell).

    ell is the Voronoi length (half the sum of the two rest edge lengths).
    EI, GJ, mbar: (M,); kbar: (M, 2).
    """
    k1, k2, m, _ = bend_twist_strains(y, a1o, to, refo)
    bend = EI * ((k1 - kbar[:, 0]) ** 2 + (k2 - kbar[:, 1]) ** 2)
    twist = GJ * (m - mbar) ** 2
    return jnp.sum(bend + twist) / (2.0 * ell)


def _vgh(f):
    return jax.jit(jax.vmap(lambda y, *p: (f(y, *p), jax.grad(f)(y, *p), jax.hessian(f)(y, *p))))


_stretch_vgh = _vgh(stretch_energy)
_stretch_val = jax.jit(jax.vmap(stretch_energy))
_bend_vgh = _vgh(bend_twist_energy)
_bend_val = jax.jit(jax.vmap(bend_twist_energy))
_stretch_strain = jax.jit(jax.vmap(stretch_strain))
_bend_strains = jax.jit(jax.vmap(bend_twist_strains))


# --------------------------------------------------------------------------- padding helpers

def _padded(n):
    return max(PAD, ((n + PAD - 1) // PAD) * PAD)


def _pad(a, n_to, fill):
    """Pad axis 0 of a to n_to rows using the given fill row."""
    a = np.asarray(a, dtype=float)
    if a.shape[0] == n_to:
        return a
    out = np.empty((n_to,) + a.shape[1:])
    out[: a.shape[0]] = a
    out[a.shape[0]:] = fill
    return out


_DUMMY_STRETCH_Y = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
_DUMMY_BEND_Y = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0])
_DUMMY_A1O = np.array([[0.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
_DUMMY_TO = np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])


def stretch_vgh(y, ebar, ks, epsbar, value_only=False):
    """Batched stretch energy, gradients (N, 6) and Hessians (N, 6, 6) for N edges."""
    n = y.shape[0]
    m = ks.shape[1]
    npad = _padded(n)
    args = (
        _pad(y, npad, _DUMMY_STRETCH_Y),
        _pad(ebar, npad, 1.0),
        _pad(ks, npad, np.zeros(m)),
        _pad(epsbar, npad, np.zeros(m)),
    )
    if value_only:
        return float(np.sum(np.asarray(_stretch_val(*args))[:n]))
    e, g, h = _stretch_vgh(*args)
    return float(np.sum(np.asarray(e)[:n])), np.asarray(g)[:n], np.asarray(h)[:n]


def bend_vgh(y, a1o, to, refo, ell, EI, kbar, GJ, mbar, value_only=False):
    """Batched bend-twist energy, gradients (N, 11) and Hessians (N, 11, 11)."""
    n = y.shape[0]
    m = EI.shape[1]
    npad = _padded(n)
    args = (
        _pad(y, npad, _DUMMY_BEND_Y),
        _pad(a1o, npad, _DUMMY_A1O),
        _pad(to, npad, _DUMMY_TO),
        _pad(refo, npad, 0.0),
        _pad(ell, npad, 1.0),
        _pad(EI, npad, np.zeros(m)),
        _pad(kbar, npad, np.zeros((m, 2))),
        _pad(GJ, npad, np.zeros(m)),
        _pad(mbar, npad, np.zeros(m)),
    )
    if value_only:
        return float(np.sum(np.asarray(_bend_val(*args))[:n]))
    e, g, h = _bend_vgh(*args)
    return float(np.sum(np.asarray(e)[:n])), np.asarray(g)[:n], np.asarray(h)[:n]


def stretch_strains(y, ebar):
    n = y.shape[0]
    npad = _padded(n)
    return np.asarray(_stretch_strain(_pad(y, npad, _DUMMY_STRETCH_Y), _pad(ebar, npad, 1.0)))[:n]


def bend_strains(y, a1o, to, refo):
    """Returns k1, k2, m, ref arrays of length N."""
    n = y.shape[0]
    npad = _padded(n)
    out = _bend_strains(
        _pad(y, npad, _DUMMY_BEND_Y), _pad(a1o, npad, _DUMMY_A1O), _pad(to, npad, _DUMMY_TO), _pad(refo, npad, 0.0)
    )
    return tuple(np.asarray(o)[:n] for o in out)


def project_psd(H):
    """Clamp negative eigenvalues of a batch of symmetric matrices (N, k, k) to zero."""
    w, V = np.linalg.eigh(H)
    w = np.maximum(w, 0.0)
    return np.einsum("nij,nj,nkj->nik", V, w, V)
