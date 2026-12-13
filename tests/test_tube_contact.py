"""M0 verification: thick-thread contact (vertex-segment barrier and conservative CCD)."""
import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.contact import TubeContact

R = 0.25e-3
THICK = 2 * R
DHAT = 0.02 * R


def stacked_chains(gap, n=11, h=0.05e-3, offset=0.01e-3):
    """Two parallel threads of n vertices, the second resting on the first at the given gap."""
    a = np.stack([np.arange(n) * h, np.zeros(n), np.zeros(n)], axis=1)
    b = a + np.array([offset, 0.0, THICK + gap])
    return np.concatenate([a, b]), n


def contact_for(x, n=11):
    tc = TubeContact(THICK, DHAT, kappa=1.0)
    tc.set_topology(x, thread_id=np.repeat([0, 1], n), edge_len=0.05e-3)
    tc.build_candidates(x)
    return tc


@pytest.mark.parametrize("gap_frac", [0.5, 1e-2, 1e-4 * 2])
def test_parallel_stacked_threads_get_full_push_back(gap_frac):
    x, n = stacked_chains(gap_frac * DHAT)
    tc = contact_for(x)
    g, H, m = tc.gradient_hessian(x)
    top = np.arange(len(x) - n, len(x))
    Fz = -g.reshape(-1, 3)[top, 2].sum()
    assert m > 0 and Fz > 0


def test_energy_is_exactly_repeatable():
    x, _ = stacked_chains(0.3 * DHAT)
    tc = contact_for(x)
    vals = [tc.energy(x) for _ in range(10)]
    assert max(vals) == min(vals)


def test_gradient_matches_finite_differences():
    x, _ = stacked_chains(0.3 * DHAT)
    tc = contact_for(x)
    g, _, _ = tc.gradient_hessian(x)
    d = np.random.default_rng(1).standard_normal(x.shape) * 1e-3 * DHAT
    eps = 1.0
    fd = (tc.energy(x + eps * d) - tc.energy(x - eps * d)) / (2 * eps)
    assert abs(fd - g @ d.ravel()) <= 1e-5 * np.linalg.norm(g) * np.linalg.norm(d)


def test_ccd_never_lets_a_gap_close():
    rng = np.random.default_rng(5)
    x0, _ = stacked_chains(0.5 * DHAT)
    tc = contact_for(x0)
    for _ in range(20):
        x1 = x0 + rng.standard_normal(x0.shape) * 0.02 * R
        tc.build_candidates(x0, x1)
        a = tc.step_size(x0, x1)
        xa = x0 + a * (x1 - x0)
        # every candidate pair keeps at least shrink * its starting gap (same-thread pairs: to their chord)
        g0 = tc.gaps(x0)
        ga = tc.gaps(xa)
        assert np.all(ga >= tc.shrink * g0 - 1e-15)
        # and a brute-force check along the path finds no pair below its required distance
        for s in np.linspace(0, a, 25):
            assert np.all(tc.gaps(x0 + s * (x1 - x0)) > 0)


def crossing_edges(z):
    """Two one-edge threads crossing at right angles, centrelines z apart at the crossing."""
    L = 0.4e-3
    x = np.array([[-L, 0.0, 0.0], [L, 0.0, 0.0], [0.0, -L, z], [0.0, L, z]])
    tc = TubeContact(THICK, DHAT, kappa=1.0)
    tc.set_topology(x, thread_id=np.array([0, 0, 1, 1]), edge_len=2 * L)
    return x, tc


def test_split_vetoed_where_edge_interiors_cross_inside_thickness():
    """Vertex-segment pairs miss crossing edge interiors: every vertex is clear, yet the midpoints overlap."""
    x, tc = crossing_edges(THICK - 0.2 * DHAT)
    tc.build_candidates(x)
    assert tc.min_gap(x) > DHAT                       # no vertex sees the overlap
    assert tc.clearance(x, 0.5 * (x[0] + x[1]), 0) < 0  # the midpoint is inside the other thread
    assert not tc.can_split(x, 0)
    x, tc = crossing_edges(THICK + 2 * DHAT)
    assert tc.can_split(x, 0)


def test_step_from_interpenetrating_state_raises_instead_of_freezing():
    """A step that starts with strands inside each other has no admissible point: it must say so, not
    return a zero-length step reported as converged."""
    from vtp2.rod import Rod
    from vtp2.solver.stepper import InfeasibleStepError, Stepper
    h = 0.05e-3
    a = np.stack([np.arange(10) * h, np.zeros(10), np.full(10, 1e-3)], axis=1)
    b = a[::-1] + np.array([0.0, 0.0, 0.9 * THICK])     # second leg 10% inside the first
    x = np.concatenate([a, b])
    rod = Rod(x, radius=R, density=1000.0, E=1e6, G=1e6 / 3, natural="initial")
    tc = TubeContact(THICK, DHAT, kappa=1.0)
    tc.set_topology(x, thread_id=np.repeat([0, 1], 10), edge_len=h)
    st = Stepper(rod, h=1e-3, self_contact=tc, tol_x=1e-3 * h)
    with pytest.raises(InfeasibleStepError, match="thread gap"):
        st.step()


def _arc_thread(radius, degrees, h=0.02e-3):
    """One thread along a planar circular arc of the given radius and angle."""
    L = radius * np.radians(degrees)
    t = np.linspace(0.0, L / radius, int(round(L / h)) + 1)
    return np.stack([radius * np.cos(t), radius * np.sin(t), np.zeros_like(t)], axis=1)


def _single(x):
    tc = TubeContact(THICK, DHAT, kappa=1.0)
    tc.set_topology(x)
    tc.begin_step(x)
    tc.build_candidates(x)
    return tc


def test_chord_rises_smoothly_to_the_thickness():
    x = _arc_thread(2 * R, 200)
    tc = _single(x)
    L = np.linspace(0.0, 2 * tc.half_turn, 41)
    chord = np.where(L < tc.half_turn, 2 * R * np.sin(L / (2 * R)), THICK)
    assert np.all(np.diff(chord) >= -1e-15) and chord[-1] == THICK
    assert 2 * R * np.sin(tc.half_turn / (2 * R)) == pytest.approx(THICK)  # continuous at the half-turn


def test_straight_thread_never_touches_itself():
    n = 81
    x = np.stack([np.arange(n) * 0.02e-3, np.zeros(n), np.zeros(n)], axis=1)
    tc = _single(x)
    assert len(tc.candidates) > 0                     # pairs beyond the neighbour length are checked...
    assert np.all(tc.gaps(x) >= 10 * DHAT * 0.99)     # ...and a straight thread clears its chord easily
    assert tc.energy(x) == 0.0


def test_a_coil_may_bend_to_radius_r_but_not_come_back_through_itself():
    ok = _arc_thread(1.2 * R, 240)                    # ends 2.4 r sin(120 deg) = 2.08 r apart: clear
    tc = _single(ok)
    assert np.isfinite(tc.energy(ok)) and tc.min_gap(ok) > 0 and tc.tolerated == 0
    # winding the same thread on to 300 degrees would bring its ends 1.2 r apart: the move is stopped short
    L = 1.2 * R * np.radians(240)
    t = np.linspace(0.0, np.radians(300), len(ok))
    wound = np.stack([1.2 * R * np.cos(t), 1.2 * R * np.sin(t), np.zeros_like(t)], axis=1)
    wound *= L / (1.2 * R * np.radians(300))         # same length: a smaller, tighter coil
    tc.build_candidates(ok, wound)
    a = tc.step_size(ok, wound)
    assert a < 1.0
    assert np.all(tc.gaps(ok + a * (wound - ok)) > 0)


def test_an_existing_self_overlap_is_tolerated_and_counted():
    bad = _arc_thread(1.2 * R, 300)                   # ends 1.2 r apart, beyond a half-turn along the thread
    tc = _single(bad)
    assert tc.tolerated > 0                           # held back until it separates, not admitted inside
    assert np.isfinite(tc.energy(bad)) and np.all(tc.gaps(bad) > 0)


def test_a_bend_cannot_be_tightened_below_the_thread_radius():
    x0 = _arc_thread(1.05 * R, 150)
    tc = _single(x0)
    assert np.isfinite(tc.energy(x0))
    # the same arc length wound onto radius 0.8 r: a bend tighter than the tube allows
    L = 1.05 * R * np.radians(150)
    t = np.linspace(0.0, L / (0.8 * R), len(x0))
    x1 = np.stack([0.8 * R * np.cos(t), 0.8 * R * np.sin(t), np.zeros_like(t)], axis=1)
    x1 += x0[0] - x1[0]
    tc.build_candidates(x0, x1)
    a = tc.step_size(x0, x1)
    assert a < 1.0
    xa = x0 + a * (x1 - x0)
    assert np.all(tc.gaps(xa) > 0)
