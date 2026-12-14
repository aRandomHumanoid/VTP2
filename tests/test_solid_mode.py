"""A solidifying mode is born stress-free in the current shape (rate form), and the card's solid modulus fades with
temperature (reports/TPU thread elasticity during cooling.md)."""
from pathlib import Path

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.material import MaterialCard
from vtp2.rod import Rod

ROOT = Path(__file__).resolve().parents[1]
E_SOLID = 1.0e6


def arc(n, radius, angle, length_scale=1.0):
    """Vertices on a circular arc of the given radius, turning through `angle`, stretched by length_scale."""
    phi = np.linspace(0.0, angle, n)
    R = radius * length_scale
    return np.stack([R * np.sin(phi), R * (1.0 - np.cos(phi)), np.zeros(n)], axis=1)


def solid_rod(n=9):
    """A straight rod whose only mode is elastic (lambda = inf) and starts with zero modulus."""
    x = np.stack([np.linspace(0.0, 0.01, n), np.zeros(n), np.zeros(n)], axis=1)
    rod = Rod(x, radius=2.5e-4, density=1200.0, E=[E_SOLID], G=[E_SOLID / 3], relax=[np.inf])
    rod.mod_s[:] = 0.0
    rod.mod_b[:] = 0.0
    return rod


def move_to(rod, x):
    """Put the rod at positions x, keeping its frames consistent (as a converged step would)."""
    rod.prepare_step(None)
    rod.commit(np.concatenate([x.ravel(), rod.theta]), 1e-3)


def bend_moment(rod):
    _, s_b, _ = rod.stresses()
    return s_b[:, 0, :]


def test_solid_grown_on_a_bent_rod_holds_that_shape_without_stress():
    rod = solid_rod()
    bent = arc(rod.n, 0.004, 2.0)
    move_to(rod, bent)
    rod.set_mode_modulus(0, np.ones(rod.n - 1), np.ones(rod.n - 2))
    s_ax, s_b, s_t = rod.stresses()
    assert np.allclose(s_ax, 0.0, atol=1e-12) and np.allclose(s_b, 0.0, atol=1e-12) and np.allclose(s_t, 0.0)
    # straightening it again is resisted: the solid remembers the arc it was born in, not the straight extrudate
    move_to(rod, np.stack([np.linspace(0.0, 0.01, rod.n), np.zeros(rod.n), np.zeros(rod.n)], axis=1))
    assert np.max(np.abs(bend_moment(rod))) > 0.0


def test_the_secant_law_would_push_the_arc_back_toward_straight():
    rod = solid_rod()
    move_to(rod, arc(rod.n, 0.004, 2.0))
    rod.set_mode_modulus(0, np.ones(rod.n - 1), np.ones(rod.n - 2), stress_free_growth=False)
    assert np.max(np.abs(bend_moment(rod))) > 0.0      # stress of deformation that happened before it solidified


def test_growth_keeps_the_stress_continuous_and_counts_strain_from_each_increment():
    """Half the modulus grows at shape A, the other half at shape B: at B the stress is half the modulus times the
    strain from A to B, before and right after the second increment; at shape C each half counts from its own birth."""
    rod = solid_rod()
    A, B, C = (arc(rod.n, 0.004, 2.0, s) for s in (1.0, 1.01, 1.03))
    move_to(rod, A)
    rod.set_mode_modulus(0, np.full(rod.n - 1, 0.5), np.full(rod.n - 2, 0.5))
    move_to(rod, B)
    before = rod.stresses()[0][:, 0].copy()
    rod.set_mode_modulus(0, np.ones(rod.n - 1), np.ones(rod.n - 2))
    after = rod.stresses()[0][:, 0]
    assert np.allclose(after, before, rtol=1e-12)
    assert np.all(before > 0.0)                         # stretched by 1% since A
    eA, eB, eC = (rod.strains(np.concatenate([x.ravel(), rod.theta]))[0] for x in (A, B, C))
    move_to(rod, C)
    expected = rod.area * E_SOLID * (0.5 * (eC - eA) + 0.5 * (eC - eB))
    assert np.allclose(rod.stresses()[0][:, 0], expected, rtol=1e-9)


def test_a_falling_modulus_releases_stress_and_regrowth_starts_from_the_current_shape():
    rod = solid_rod()
    move_to(rod, arc(rod.n, 0.004, 2.0))
    rod.set_mode_modulus(0, np.ones(rod.n - 1), np.ones(rod.n - 2))
    move_to(rod, arc(rod.n, 0.004, 2.0, 1.02))
    full = rod.stresses()[0][:, 0].copy()
    rod.set_mode_modulus(0, np.full(rod.n - 1, 0.25), np.full(rod.n - 2, 0.25))   # reheated: f(T) falls
    assert np.allclose(rod.stresses()[0][:, 0], 0.25 * full, rtol=1e-12)
    rod.set_mode_modulus(0, np.ones(rod.n - 1), np.ones(rod.n - 2))               # cooled again in this shape
    assert np.allclose(rod.stresses()[0][:, 0], 0.25 * full, rtol=1e-12)


def test_card_solid_factor_and_ordering_window():
    card = MaterialCard.load(ROOT / "materials" / "ninjaflex85a_placeholder.yaml")
    f = card.solid_temperature_factor(np.array([0.0, 25.0, 60.0, 100.0, 130.0, 160.0, 230.0]) + 273.15)
    assert np.allclose(f, [1.0, 1.0, 0.8, 0.6, 0.25, 0.0, 0.0])
    nk = card.nakamura
    assert nk.T_max == pytest.approx(368.15)
    # D is a full width at half maximum, narrower on the hot side
    assert nk.rate(nk.T_max + nk.D_above / 2) == pytest.approx(0.5 * nk.K_max)
    assert nk.rate(nk.T_max - nk.D / 2) == pytest.approx(0.5 * nk.K_max)
    half_time = lambda T: np.sqrt(np.log(2.0)) / nk.rate(T + 273.15)   # chi = 1/2 at constant T, n = 2
    assert half_time(95.0) == pytest.approx(83.0, rel=0.01)
    assert 2.5 * 60 < half_time(110.0) < 4.0 * 60
    assert 10 * 60 < half_time(120.0) < 22 * 60
    assert 5 * 3600 < half_time(25.0) < 110 * 3600


def test_card_melt_matches_the_recommended_stiffness_along_cooling():
    """Table 2 of reports/TPU thread elasticity during cooling.md: zero-shear viscosity and 1 s relaxation modulus."""
    card = MaterialCard.load(ROOT / "materials" / "ninjaflex85a_placeholder.yaml")
    assert card.zero_shear_viscosity == pytest.approx(420.0, rel=0.01)
    for T_C, G1 in ((210.0, 70.0), (172.0, 1.2e3), (137.0, 6.6e3), (60.0, 0.30e6)):
        lam = card.shift_factor(T_C + 273.15) * card.prony_lambda
        assert np.sum(card.prony_G * np.exp(-1.0 / lam)) == pytest.approx(G1, rel=0.05)
