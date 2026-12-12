"""M0 verification: the Newton stepper against closed forms and contact invariants."""
import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.contact import PlaneContact, TubeContact as SelfContact
from vtp2.rod import Rod
from vtp2.solver import Stepper


def test_cantilever_static_deflection_matches_beam_theory():
    """A clamped rod under gravity; one huge backward-Euler step lands on the static equilibrium."""
    L, n, r, E, rho, g = 0.3, 61, 0.002, 2.0e8, 1000.0, 9.81
    rod = Rod.straight([0, 0, 0], [1, 0, 0], L, n - 1, radius=r, density=rho, E=E, G=E / 3)
    st = Stepper(rod, h=100.0, gravity=(0, 0, -g), max_iter=100)
    clamp = np.concatenate([rod.position_dofs([0, 1]), rod.twist_dofs([0])])
    info = st.step(clamp, rod.q()[clamp])
    assert info.converged
    EI = E * np.pi * r**4 / 4
    w = rho * g * np.pi * r**2
    # the clamp sits at vertex 1, so the free length is L - h
    Lf = L - L / (n - 1)
    expected = w * Lf**4 / (8 * EI)
    tip = -(rod.x[-1, 2] - 0.0)
    assert tip == pytest.approx(expected, rel=0.03)


def test_rod_settles_on_plane_without_penetration():
    r = 0.002
    rod = Rod.straight([0, 0, 0.02], [1, 0, 0], 0.2, 40, radius=r, density=1000.0, E=1e6, G=1e6 / 3)
    plane = PlaneContact(z0=0.0, dhat=0.02 * r, kappa=1e3, mu=0.5)
    st = Stepper(rod, h=2e-3, plane=plane)
    for _ in range(150):
        info = st.step()
        assert info.converged
        assert np.all(rod.x[:, 2] - r > 0.0)
    assert np.all(rod.x[:, 2] - r < 0.02 * r)  # resting inside the barrier range
    assert np.max(np.abs(rod.v)) < 1e-2


def test_falling_rod_onto_crossing_rod_never_intersects():
    """A rod bent into a U falls so one arm crosses the other arm's footprint; contact must hold."""
    r = 0.002
    s = np.linspace(0, 1, 81)
    # an S-shaped curve in xy whose middle passes over its own first part when dropped
    pts = []
    for t in s:
        if t < 0.4:
            pts.append([t * 0.25, 0.0, 0.006])
        elif t < 0.6:
            a = (t - 0.4) / 0.2 * np.pi
            pts.append([0.1 + 0.02 * np.sin(a), 0.02 - 0.02 * np.cos(a), 0.006 + 0.01 * np.sin(a)])
        else:
            pts.append([0.1 - (t - 0.6) * 0.25, 0.04 - (t - 0.6) * 0.1, 0.006 + 0.004])
    x = np.array(pts)
    x[:, 1] *= np.where(np.arange(len(x)) > 60, 0.0, 1.0)  # last arm lands on top of the first arm
    x[61:, 2] = 0.006 + 2.5 * r
    rod = Rod(x, radius=r, density=1000.0, E=1e6, G=1e6 / 3, natural="initial")
    sc = SelfContact(thickness=2 * r, dhat=0.02 * r, kappa=1e2)
    sc.set_topology(rod.x)
    assert sc.min_distance(rod.x) > 2 * r
    plane = PlaneContact(z0=0.0, dhat=0.02 * r, kappa=1e3, mu=0.3)
    st = Stepper(rod, h=2e-3, self_contact=sc, plane=plane)
    for _ in range(80):
        info = st.step()
        assert info.converged
        assert sc.min_distance(rod.x) > 2 * r
        assert np.all(rod.x[:, 2] - r > 0.0)
