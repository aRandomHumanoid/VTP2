"""M1/M2 verification: Maxwell modes against analytical solutions; material insertion conserves volume."""
import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.nozzle import AnalyticNozzle, NozzleFeeder
from vtp2.rod import Rod
from vtp2.solver import Stepper


def stretched_rod(eps0, E, lam, n=6, L=0.1, r=0.002):
    E = np.asarray(E, dtype=float)
    rod = Rod.straight([0, 0, 0], [1, 0, 0], L, n - 1, radius=r, density=1000.0, E=E, G=E / 3, relax=lam)
    q = rod.q()
    x, th = rod.split(q)
    x = x * np.array([1 + eps0, 1, 1])
    return rod, np.concatenate([x.ravel(), th])


def test_maxwell_relaxation_under_held_strain():
    """Strain ramped over one step and then held: stress decays exactly as the convolution solution."""
    E, lam, h, eps0 = 1.0e6, 0.05, 0.004, 0.01
    rod, q_held = stretched_rod(eps0, [E], [lam])
    t, stresses = 0.0, []
    for k in range(60):
        rod.prepare_step(h)
        rod.commit(q_held, h)
        t += h
        stresses.append(rod.stresses()[0][:, 0].mean() / rod.area.mean())
    u_h = eps0 * (lam / h) * (1 - np.exp(-h / lam))
    times = h * np.arange(1, 61)
    expected = E * u_h * np.exp(-(times - h) / lam)
    assert np.allclose(stresses, expected, rtol=1e-6)


def test_viscous_limit_gives_trouton_stretching():
    """One fast mode (lambda << h, E lambda = 3 mu) gives axial force 3 mu A eps_dot."""
    mu, h = 50.0, 1e-3
    lam = 1e-7
    E = 3 * mu / lam
    rate = 0.5  # 1/s
    rod = Rod.straight([0, 0, 0], [1, 0, 0], 0.1, 5, radius=0.002, density=1000.0, E=[E], G=[E / 3], relax=[lam])
    for k in range(1, 21):
        rod.prepare_step(h)
        x = rod.x.copy()
        x[:, 0] = np.linspace(0, 0.1, rod.n) * (1 + rate * k * h)
        rod.commit(np.concatenate([x.ravel(), rod.theta]), h)
    force = rod.stresses()[0][:, 0].mean()
    eps_dot = rate / (1 + rate * 20 * h)  # engineering strain rate referred to the rest length
    expected = 3 * mu * rod.area.mean() * rate
    assert force == pytest.approx(expected, rel=1e-3)
    assert eps_dot > 0


def test_elastic_mode_is_unaffected_by_relaxation_machinery():
    E, eps0 = 1.0e6, 0.02
    rod, q_held = stretched_rod(eps0, [E], [np.inf])
    for _ in range(10):
        rod.prepare_step(0.01)
        rod.commit(q_held, 0.01)
    assert rod.stresses()[0][:, 0].mean() / rod.area.mean() == pytest.approx(E * eps0, rel=1e-9)


def test_insertion_conserves_extruded_volume_and_spacing():
    r0, h0, C, h = 2.5e-4, 5e-5, 0.03, 8e-4
    nz = AnalyticNozzle(position0=(0, 0, 0.003), axis=(0, 0, -1), speed=C)
    mu = 1000.0
    lam = 1e-7
    rod = NozzleFeeder.initial_rod(nz, h0, 4, radius=r0, density=1200.0, E=[3 * mu / lam], G=[mu / lam],
                                   relax=[lam], conserve_volume=True)
    feeder = NozzleFeeder(rod, nz, h0)
    v0 = rod.volume.sum()
    st = Stepper(rod, h=h, gravity=(0, 0, -9.81))
    steps = 60
    for _ in range(steps):
        dofs, vals, _ = feeder.before_step(h)
        info = st.step(dofs, vals)
        assert info.converged
        feeder.after_step(h)
    extruded = np.pi * r0**2 * C * h * steps
    assert rod.volume.sum() - v0 == pytest.approx(extruded, rel=1e-9)
    assert rod.ebar[:-1].max() <= h0 * (1 + 1e-9)
    assert rod.n > 4 + 0.8 * C * h * steps / h0
