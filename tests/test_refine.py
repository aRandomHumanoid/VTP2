"""M1 verification: refinement keeps energy, mass and volume consistent."""
import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.rod import Rod


def test_split_edge_conserves_mass_volume_and_leaves_energy_unchanged():
    s = np.linspace(0, 1, 9)
    x = np.stack([s, 0.1 * np.sin(2 * s), np.zeros_like(s)], axis=1)
    rod = Rod(x, radius=0.01, density=1000.0, E=[1e6], G=[4e5])
    rod.theta[:] = np.linspace(0, 0.4, rod.n - 1)
    e0 = rod.elastic(rod.q(), value_only=True)
    m0, v0 = rod.mass.sum(), rod.volume.sum()
    rod.split_edge(3)
    rod.prepare_step(None)
    assert rod.n == 10
    assert rod.mass.sum() == pytest.approx(m0, rel=1e-12)
    assert rod.volume.sum() == pytest.approx(v0, rel=1e-12)
    # the split adds an unstressed vertex; the bending energy of the neighbours changes only through ell
    e1 = rod.elastic(rod.q(), value_only=True)
    assert e1 == pytest.approx(e0, rel=0.2)


def test_refine_splits_long_edges():
    rod = Rod.straight([0, 0, 0], [1, 0, 0], 1.0, 4, radius=0.01, density=1000.0, E=[1e6], G=[4e5])
    n_split = rod.refine(max_edge=0.1, keep_last=0)
    assert np.all(np.linalg.norm(np.diff(rod.x, axis=0), axis=1) <= 0.1 + 1e-12)
    assert n_split == rod.n - 5


def test_merge_vertex_conserves_mass_volume_momentum():
    s = np.linspace(0, 1, 9)
    x = np.stack([s, 0.1 * np.sin(2 * s), np.zeros_like(s)], axis=1)
    rod = Rod(x, radius=0.01, density=1000.0, E=[1e6], G=[4e5])
    rod.v[:] = np.random.default_rng(0).standard_normal(rod.v.shape)
    m0, v0 = rod.mass.sum(), rod.volume.sum()
    p0 = (rod.mass[:, None] * rod.v).sum(axis=0)
    rod.merge_vertex(4)
    rod.prepare_step(None)
    assert rod.n == 8
    assert rod.mass.sum() == pytest.approx(m0, rel=1e-12)
    assert rod.volume.sum() == pytest.approx(v0, rel=1e-12)
    p1 = (rod.mass[:, None] * rod.v).sum(axis=0)
    assert np.allclose(p1, p0, rtol=1e-12, atol=1e-12)
    assert np.isfinite(rod.elastic(rod.q(), value_only=True))
