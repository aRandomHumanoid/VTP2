"""M4 verification: neck growth against the Frenkel-Pokluda small-angle solution; weld formation at the
interface temperature, attachment, healing, strength and remapping; tack mechanics."""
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
    w.r, w.a, w.k, w.te = np.array([[2 * a, 0.0, 0.0]]), np.array([a]), np.array([0.0]), np.zeros(1)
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
    w.r = rng.standard_normal((2, 3))
    w.k = np.array([3.0, 7.0])
    w.theta, w.a, w.te = np.zeros(2), np.ones(2), np.zeros(2)
    g, H = w.gradient_hessian(x)
    d = rng.standard_normal(x.shape)
    eps = 1e-6
    fd = (w.energy(x + eps * d) - w.energy(x - eps * d)) / (2 * eps)
    assert fd == pytest.approx(g @ d.ravel(), rel=1e-6)
    gp, _ = w.gradient_hessian(x + eps * d)
    gm, _ = w.gradient_hessian(x - eps * d)
    np.testing.assert_allclose((gp - gm) / (2 * eps), H @ d.ravel(), rtol=1e-6, atol=1e-9)
    assert np.linalg.eigvalsh(H.toarray()).min() > -1e-10


def _folded(n=60, r=2.5e-4):
    """One thread whose vertices 40..59 lie on top of, and touch, vertices 0..19."""
    x = np.zeros((n, 3))
    x[:, 0] = np.arange(n) * 0.5 * r
    x[40:, 0] = x[:20, 0]
    x[40:, 2] = 2 * r
    return x


def test_weld_detection_respects_interface_temperature_and_thread_exclusion():
    r, n = 2.5e-4, 60
    x = _folded(n, r)
    T = np.full(n, 500.0)
    T[:10] = 300.0                 # interface (500 + 300) / 2 = 400 K: below 450 K, no weld
    w = Welds(exclude=16)
    created = w.detect(x, T, 450.0, np.full(n, r), 0.02 * r)
    assert created > 0
    assert np.all(np.abs(w.j - w.i) > 16)
    assert np.all(0.5 * (T[w.i] + T[w.j]) >= 450.0)
    assert np.all(w.i >= 10)


def test_hot_strand_welds_to_cooler_strand_when_the_mean_is_hot_enough():
    """The interface sits at the mean of the two skins: 500 K landing on 420 K meets at 460 K, above a 450 K
    weld temperature, although the old strand alone is below it."""
    r, n = 2.5e-4, 60
    x = _folded(n, r)
    T = np.full(n, 420.0)
    T[40:] = 500.0
    w = Welds(exclude=16)
    assert w.detect(x, T, 450.0, np.full(n, r), 0.02 * r) > 0
    assert np.all(T[w.i] < 450.0) and np.all(T[w.j] > 450.0)
    T[40:] = 470.0                 # mean 445 K: no weld
    w2 = Welds(exclude=16)
    assert w2.detect(x, T, 450.0, np.full(n, r), 0.02 * r) == 0


def test_new_weld_holds_from_first_contact_and_resists_sliding():
    r, n = 2.5e-4, 60
    x = _folded(n, r)
    w = Welds(exclude=16, k_attach=5.0)
    w.detect(x, np.full(n, 500.0), 450.0, np.full(n, r), 0.02 * r)
    assert np.all(w.k == 5.0)                       # attached before any neck growth
    w.set_stiffness(np.full(len(w), 1e3))          # a soft, barely necked bond never weakens the attachment
    assert np.all(w.k >= 5.0)
    slid = x.copy()
    slid[40:, 0] += 0.1 * r                        # the upper strand slides along the lower one
    assert w.energy(x) == 0.0
    assert w.energy(slid) == pytest.approx(0.5 * 5.0 * (0.1 * r) ** 2 * len(w))  # first-order resistance


def test_healing_follows_the_quarter_power_law_and_sets_capacity():
    w = Welds(t_full=2.0, strength=1.5e7)
    w.i, w.j, w.r = np.array([0]), np.array([30]), np.zeros((1, 3))
    w.theta, w.a, w.k, w.te = np.array([0.3]), np.array([2.5e-4]), np.array([1.0]), np.zeros(1)
    w.heal(2.0 / 16, np.array([1.0]))              # 1/16 of the full-healing time at T_ref
    assert w.healing[0] == pytest.approx(0.5)
    assert w.capacity[0] == pytest.approx(1.5e7 * 0.5 * math.pi * (2.5e-4 * math.sin(0.3)) ** 2)
    w.heal(10.0, np.array([0.0]))                  # interface below the weld temperature: no progress
    assert w.healing[0] == pytest.approx(0.5)
    w.heal(10.0, np.array([1.0]))
    assert w.healing[0] == 1.0


def test_merge_remap_keeps_weld_force():
    rng = np.random.default_rng(5)
    x = rng.standard_normal((8, 3))
    w = Welds()
    w.i, w.j = np.array([1, 3]), np.array([5, 6])
    w.r = rng.standard_normal((2, 3))
    w.theta, w.a, w.k, w.te = np.zeros(2), np.ones(2), np.array([2.0, 3.0]), np.zeros(2)
    f_before = w.k[:, None] * ((x[w.i] - x[w.j]) - w.r)
    dx = x[4] - x[5]
    w.remap_merge(5, dx)                           # vertex 5 merges into 4; 6 becomes 5
    x2 = np.delete(x, 5, axis=0)
    assert w.i.tolist() == [1, 3] and w.j.tolist() == [4, 5]
    np.testing.assert_allclose(w.k[:, None] * ((x2[w.i] - x2[w.j]) - w.r), f_before)
    w.remap_merge(3)                               # without the offset shift, welds on the vertex are dropped
    assert w.i.tolist() == [1] and w.j.tolist() == [3]


def test_tack_well_pulls_hot_vertex_down():
    plane = PlaneContact(z0=0.0, dhat=1e-6, kappa=1.0)
    plane.tack_mask = np.array([True, False])
    plane.k_adh, plane.d_adh = 10.0, 1e-4
    x = np.array([[0, 0, 5e-5 + 1e-4], [0, 0, 5e-5 + 1e-4]])
    r = np.full(2, 1e-4)
    g, _ = plane.gradient_hessian(x, r)
    assert g[2] > 0 and g[5] == 0  # energy rises with height: the hot vertex is pulled down


# ---------------------------------------------------------------- hot welds: peel or draw

def _card():
    from pathlib import Path
    from vtp2.material import MaterialCard
    return MaterialCard.load(Path(__file__).resolve().parents[1] / "materials" / "ninjaflex85a_placeholder.yaml")


def _one_weld(te, k=5e4, a=2.5e-4):
    """Two vertices welded with centres 2a apart along z; te sets the degree of healing (t_full = 1 s)."""
    w = Welds(t_full=1.0)
    w.i, w.j = np.array([1]), np.array([0])
    w.r = np.array([[0.0, 0.0, 2 * a]])
    w.theta, w.a, w.k, w.te = np.array([1e-3]), np.array([a]), np.array([k]), np.array([te])
    w.set_failure(W_coh=0.06, G_heal=20.0, a_floor=1.5e-5)
    x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2 * a]])
    return w, x


def test_welds_stay_permanent_without_failure_parameters():
    w, x = _one_weld(te=0.0)
    w.failure = None
    assert w.update_failure(x + np.array([[0, 0, 0], [0, 0, 1e-3]]), np.full(2, 480.0), 423.15, np.ones(2),
                            _card().melt_moduli) == 0 and len(w) == 1


def test_a_healed_hot_weld_draws_a_string_and_lets_go():
    c = _card()
    w, x0 = _one_weld(te=1.0)                       # fully healed: Gamma about 20 J/m^2 (1 + tan d)
    T, rate = np.full(2, 483.15), np.ones(2)
    for k in range(1, 6000):
        if not len(w):
            break
        x = x0.copy(); x[1, 2] += 1e-6 * k
        w.update_failure(x, T, 423.15, rate, c.melt_moduli)
        if len(w):
            assert w.mode[0] == 2 and w.D[0] == 0.0
    assert not len(w) and w.drawn_off == 1 and w.peeled == 0


def test_a_fresh_weld_on_a_cooler_strand_peels_when_pulled_fast():
    c = _card()
    w, x0 = _one_weld(te=0.0)                       # unhealed: Gamma ~ 2 gamma (1 + tan d)
    T, rate = np.array([400.0, 470.0]), np.full(2, 100.0)   # interface 162 C, pulled at 100/s
    for k in range(1, 3000):
        if not len(w):
            break
        x = x0.copy(); x[1, 2] += 1e-7 * k
        w.update_failure(x, T, 423.15, rate, c.melt_moduli)
        if len(w):
            assert w.mode[0] == 1
    assert not len(w) and w.peeled == 1


def test_cool_welds_never_fail():
    w, x0 = _one_weld(te=0.0)
    x = x0.copy(); x[1, 2] += 1e-3
    assert w.update_failure(x, np.full(2, 400.0), 423.15, np.full(2, 100.0), _card().melt_moduli) == 0
    assert len(w) == 1 and w.D[0] == 0.0


def test_a_damaged_weld_tie_softens_consistently():
    rng = np.random.default_rng(4)
    w, x = _one_weld(te=0.0)
    w._ensure_state(); w.D[:] = 0.6
    x = x + 1e-6 * rng.standard_normal(x.shape)
    g, H = w.gradient_hessian(x)
    d = rng.standard_normal(x.shape); eps = 1e-9
    fd = (w.energy(x + eps * d) - w.energy(x - eps * d)) / (2 * eps)
    assert fd == pytest.approx(g @ d.ravel(), rel=1e-5)
    assert H[2, 2] == pytest.approx(0.4 * 5e4)
