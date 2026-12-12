"""M4 verification: neck growth against the Frenkel-Pokluda small-angle solution; weld and tack mechanics."""
import math

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.contact import PlaneContact
from vtp2.welding import Welds, pokluda_rate


def test_neck_growth_matches_small_angle_limit():
    """theta^2 = Gamma t / (a mu) early on; the integrated neck must agree within 5% (design gate)."""
    gamma, a, mu = 0.03, 2.5e-4, 1000.0
    w = Welds(theta0=1e-4)
    w.i, w.j = np.array([0]), np.array([100])
    w.L0, w.a, w.k = np.array([2 * a]), np.array([a]), np.array([0.0])
    w.theta = np.array([1e-4])
    t_end = 0.02 * a * mu / gamma  # theta ~ 0.14 rad: still the small-angle regime
    w.grow(t_end, gamma, np.array([mu]), substeps=2000)
    expected = math.sqrt(1e-8 + gamma * t_end / (a * mu))
    assert w.theta[0] == pytest.approx(expected, rel=0.05)


def test_neck_angle_saturates_at_quarter_turn():
    assert pokluda_rate(np.array(0.5 * math.pi), 0.03, 2.5e-4, 1000.0) == pytest.approx(0.0, abs=1e-12)


def test_weld_gradient_matches_finite_differences():
    rng = np.random.default_rng(3)
    x = rng.standard_normal((6, 3))
    w = Welds()
    w.i, w.j = np.array([0, 2]), np.array([4, 5])
    w.L0 = np.array([0.5, 2.0])
    w.k = np.array([3.0, 7.0])
    w.theta, w.a = np.zeros(2), np.ones(2)
    g, H = w.gradient_hessian(x)
    d = rng.standard_normal(x.shape)
    eps = 1e-6
    fd = (w.energy(x + eps * d) - w.energy(x - eps * d)) / (2 * eps)
    assert fd == pytest.approx(g @ d.ravel(), rel=1e-6)
    assert np.linalg.eigvalsh(H.toarray()).min() > -1e-10


def test_weld_detection_respects_temperature_and_thread_exclusion():
    r = 2.5e-4
    n = 60
    x = np.zeros((n, 3))
    x[:, 0] = np.arange(n) * 0.5 * r
    x[40:, 0] = x[:20, 0]          # vertices 40..59 lie on top of 0..19
    x[40:, 2] = 2 * r              # in contact
    T = np.full(n, 500.0)
    T[:10] = 300.0                 # cold part does not weld
    w = Welds(exclude=16)
    created = w.detect(x, T, 450.0, np.full(n, r), 0.02 * r)
    assert created > 0
    assert np.all(np.abs(w.j - w.i) > 16)
    assert np.all(T[w.i] >= 450.0) and np.all(T[w.j] >= 450.0)


def test_tack_well_pulls_hot_vertex_down():
    plane = PlaneContact(z0=0.0, dhat=1e-6, kappa=1.0)
    plane.tack_mask = np.array([True, False])
    plane.k_adh, plane.d_adh = 10.0, 1e-4
    x = np.array([[0, 0, 5e-5 + 1e-4], [0, 0, 5e-5 + 1e-4]])
    r = np.full(2, 1e-4)
    g, _ = plane.gradient_hessian(x, r)
    assert g[2] > 0 and g[5] == 0  # energy rises with height: the hot vertex is pulled down
