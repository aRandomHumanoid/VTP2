"""M0 verification: rod energies against finite differences and closed forms."""
import numpy as np
import pytest

import vtp2  # noqa: F401  (enables float64 in JAX)
from vtp2.rod import Rod

RNG = np.random.default_rng(7)


def wavy_rod(n=12, modes=1, natural="straight"):
    s = np.linspace(0.0, 1.0, n)
    x = np.stack([s, 0.1 * np.sin(3 * s), 0.05 * np.cos(5 * s)], axis=1)
    x += 0.01 * RNG.standard_normal(x.shape)
    E = np.linspace(1.0e6, 2.0e6, modes)
    rod = Rod(x, radius=0.01, density=1000.0, E=E, G=E / 3.0, natural=natural)
    # nonzero rest strains on every mode, as Maxwell modes will have
    rod.epsbar[:] = 0.01 * RNG.standard_normal(rod.epsbar.shape)
    rod.kbar[:] += 0.05 * RNG.standard_normal(rod.kbar.shape)
    rod.mbar[:] = 0.05 * RNG.standard_normal(rod.mbar.shape)
    rod.theta[:] = 0.3 * RNG.standard_normal(rod.theta.shape)
    return rod


def scaled_perturbation(rod):
    d = np.zeros(rod.ndof)
    d[: 3 * rod.n] = 1e-3 * RNG.standard_normal(3 * rod.n)
    d[3 * rod.n:] = 1e-1 * RNG.standard_normal(rod.n - 1)
    return d


@pytest.mark.parametrize("modes", [1, 3])
def test_gradient_matches_finite_differences(modes):
    rod = wavy_rod(modes=modes)
    q = rod.q()
    _, g, _ = rod.elastic(q, psd=False)
    for _ in range(5):
        d = scaled_perturbation(rod)
        eps = 1e-5
        fd = (rod.elastic(q + eps * d, value_only=True) - rod.elastic(q - eps * d, value_only=True)) / (2 * eps)
        # relative to |g||d|: a small directional derivative is otherwise drowned by round-off in E
        assert abs(fd - g @ d) <= 1e-6 * np.linalg.norm(g) * np.linalg.norm(d)


@pytest.mark.parametrize("modes", [1, 3])
def test_hessian_matches_finite_differences(modes):
    rod = wavy_rod(modes=modes)
    q = rod.q()
    _, _, H = rod.elastic(q, psd=False)
    for _ in range(5):
        d = scaled_perturbation(rod)
        eps = 1e-6
        _, gp, _ = rod.elastic(q + eps * d, psd=False)
        _, gm, _ = rod.elastic(q - eps * d, psd=False)
        fd = (gp - gm) / (2 * eps)
        hd = H @ d
        assert np.linalg.norm(fd - hd) <= 1e-6 * np.linalg.norm(fd) + 1e-9


def test_psd_hessian_is_positive_semidefinite():
    rod = wavy_rod()
    _, _, H = rod.elastic(rod.q(), psd=True)
    w = np.linalg.eigvalsh(H.toarray())
    assert w.min() > -1e-8 * w.max()


def test_circle_bending_energy():
    R, n = 0.2, 401
    phi = np.linspace(0.0, np.pi, n)
    x = np.stack([R * np.cos(phi), R * np.sin(phi), np.zeros(n)], axis=1)
    E, r = 1.0e6, 0.005
    rod = Rod(x, radius=r, density=1000.0, E=E, G=E / 3.0)
    EI = E * np.pi * r**4 / 4
    L_inner = np.sum(rod.ell)  # length covered by interior vertices
    expected = EI * L_inner / (2 * R**2)
    assert rod.elastic(rod.q(), value_only=True) == pytest.approx(expected, rel=1e-4)


def test_uniform_twist_energy():
    n, L, phi = 51, 1.0, 0.02
    rod = Rod.straight([0, 0, 0], [1, 0, 0], L, n - 1, radius=0.01, density=1000.0, E=1e6, G=4e5)
    rod.theta[:] = phi * np.arange(n - 1)
    h = L / (n - 1)
    GJ = 4e5 * np.pi * 0.01**4 / 2
    expected = GJ * phi**2 * (n - 2) / (2 * h)
    assert rod.elastic(rod.q(), value_only=True) == pytest.approx(expected, rel=1e-10)


def test_energy_unchanged_by_frame_update():
    """Committing a step re-bases the reference frames; the energy of that state must not change."""
    rod = wavy_rod()
    q1 = rod.q() + scaled_perturbation(rod)
    e_before = rod.elastic(q1, value_only=True)
    rod.commit(q1, h=1e-3)
    e_after = rod.elastic(rod.q(), value_only=True)
    assert e_after == pytest.approx(e_before, rel=1e-10)


def test_rigid_motion_costs_nothing():
    rod = Rod.straight([0, 0, 0], [1, 0, 0], 1.0, 20, radius=0.01, density=1000.0, E=1e6, G=4e5)
    c, s = np.cos(0.7), np.sin(0.7)
    Rz = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    x = rod.x @ Rz.T + np.array([0.3, -0.2, 0.5])
    q = np.concatenate([x.ravel(), rod.theta])
    assert rod.elastic(q, value_only=True) == pytest.approx(0.0, abs=1e-12)


def test_edge_collapse_barrier_keeps_edges_open():
    """Pushed hard toward zero length, an edge stops above 10% of its rest length."""
    from vtp2.solver import Stepper
    rod = Rod.straight([0, 0, 0], [1, 0, 0], 0.02, 2, radius=0.001, density=1000.0, E=1e5, G=1e5 / 3)
    st = Stepper(rod, h=1e-2, gravity=(0, 0, 0), max_iter=200)
    # clamp vertex 0, drive vertex 2 onto vertex 0's side; vertex 1 is squeezed between
    for k in range(40):
        target = rod.x[2] + np.array([-0.0005, 0, 0])
        dofs = np.concatenate([rod.position_dofs([0, 2]), rod.twist_dofs([0, 1])])
        vals = np.concatenate([rod.x[0], target, rod.theta])
        st.step(dofs, vals)
        if rod.x[2, 0] < 0.004:
            break
    lengths = np.linalg.norm(np.diff(rod.x, axis=0), axis=1)
    assert np.all(lengths > 0.1 * rod.ebar * (1 - 1e-9))
