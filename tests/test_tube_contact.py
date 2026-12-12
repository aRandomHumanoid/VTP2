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
        # every candidate pair keeps at least shrink * its starting gap
        g0 = tc.distances(x0) - THICK
        ga = tc.distances(xa) - THICK
        assert np.all(ga >= tc.shrink * g0 - 1e-15)
        # and a brute-force check along the path finds no pair below thickness
        for s in np.linspace(0, a, 25):
            assert np.all(tc.distances(x0 + s * (x1 - x0)) > THICK)
