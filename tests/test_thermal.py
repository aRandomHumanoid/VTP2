"""M2 verification: cooling, radial conduction and solidification against analytical solutions."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import j0, j1

import vtp2  # noqa: F401
from vtp2 import thermal as th
from vtp2.material import MaterialCard

ROOT = __file__.rsplit("tests", 1)[0]


def straight(n, length):
    x = np.zeros((n, 3))
    x[:, 0] = np.linspace(0, length, n)
    ell = np.full(n, length / (n - 1))
    ell[[0, -1]] *= 0.5
    return x, ell


def test_lumped_cooling_matches_exponential():
    """Small Biot number, constant h, no radiation: T - T_air decays with tau = rho cp r / (2 h)."""
    r, hconv = 2.5e-4, 50.0
    props = th.ThermalProps(density=1200.0, cp=1800.0, k=0.2, emissivity=0.0, T_air=300.0, h_override=hconv)
    n = 20
    x, ell = straight(n, 0.01)
    st = th.ThermalState.uniform(n, 480.0, shells=1, props=props)
    tau = 1200.0 * 1800.0 * r / (2 * hconv)
    dt = tau / 400
    t = 0.0
    while t < 2 * tau - 1e-12:
        th.step(st, x, np.full(n, r), ell, dt)
        t += dt
    expected = 300.0 + 180.0 * math.exp(-t / tau)
    assert st.T_mean[n // 2] == pytest.approx(expected, rel=0.02, abs=0.02 * 180)
    assert abs(st.T_mean[n // 2] - expected) < 0.02 * 180.0


def cylinder_mean_temperature(Bi, Fo, terms=40):
    zetas = []
    f = lambda z: z * j1(z) - Bi * j0(z)
    grid = np.linspace(1e-6, 3.2 * terms + 3, 20000)
    vals = f(grid)
    for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if fa * fb < 0:
            zetas.append(brentq(f, a, b))
        if len(zetas) == terms:
            break
    s = 0.0
    for z in zetas:
        C = 2 * j1(z) / (z * (j0(z) ** 2 + j1(z) ** 2))
        s += C * math.exp(-z * z * Fo) * 2 * j1(z) / z
    return s


def test_radial_conduction_matches_cylinder_series():
    """Biot = 1: 24 radial shells reproduce the analytical mean temperature of a convectively cooled cylinder."""
    R, k, rho, cp = 5e-4, 0.2, 1200.0, 1800.0
    hconv = k / R  # Bi = 1
    props = th.ThermalProps(density=rho, cp=cp, k=k, emissivity=0.0, T_air=300.0, h_override=hconv)
    n = 5
    x, ell = straight(n, 0.002)
    st = th.ThermalState.uniform(n, 400.0, shells=24, props=props)
    alpha = k / (rho * cp)
    t_end = 0.3 * R**2 / alpha
    dt = t_end / 600
    for _ in range(600):
        th.step(st, x, np.full(n, R), ell, dt)
    expected = 300.0 + 100.0 * cylinder_mean_temperature(1.0, 0.3)
    assert st.T_mean[2] == pytest.approx(expected, abs=0.02 * 100)


def test_nakamura_integral_form_is_exact_isothermal():
    nk = th.Nakamura(n=2.0, K_max=3.0, T_max=400.0, D=30.0)
    props = th.ThermalProps(h_override=0.0, emissivity=0.0, nakamura=nk)
    n = 4
    x, ell = straight(n, 0.001)
    st = th.ThermalState.uniform(n, 400.0, props=props)
    for _ in range(100):
        th.step(st, x, np.full(n, 2.5e-4), ell, 1e-3)
    assert st.chi[0] == pytest.approx(1 - math.exp(-(3.0 * 0.1) ** 2), rel=1e-6)


def test_latent_heat_raises_temperature_by_its_adiabatic_amount():
    """Adiabatic (no losses): full transformation releases L / cp of temperature rise."""
    L, cp = 2.0e4, 1800.0
    nk = th.Nakamura(n=1.0, K_max=50.0, T_max=400.0, D=1e6, latent_heat=L)
    props = th.ThermalProps(cp=cp, h_override=0.0, emissivity=0.0, nakamura=nk)
    n = 3
    x, ell = straight(n, 0.001)
    st = th.ThermalState.uniform(n, 400.0, props=props)
    for _ in range(2000):
        th.step(st, x, np.full(n, 2.5e-4), ell, 1e-3)
    assert st.chi[1] > 0.999
    assert st.T_mean[1] - 400.0 == pytest.approx(L / cp, rel=0.01)


def test_churchill_bernstein_reference_value():
    assert th.nusselt_forced(np.array(1.0)) == pytest.approx(0.786, abs=0.005)


def test_material_card_loads_and_sets_relaxation():
    card = MaterialCard.load(ROOT + "materials/ninjaflex85a_placeholder.yaml")
    assert card.status == "placeholder"
    E, G, lam = card.rod_moduli()
    assert np.isinf(lam[-1]) and E[0] == pytest.approx(3 * G[0])
    from vtp2.rod import Rod
    rod = Rod.straight([0, 0, 0], [1, 0, 0], 0.01, 10, radius=2.5e-4, density=card.density, E=E, G=G, relax=lam)
    T = np.full(rod.n, card.shift["T_ref"])
    card.apply(rod, T, np.zeros(rod.n))
    assert np.allclose(rod.relax_s[:, :-1], card.prony_lambda[None, :])
    card.apply(rod, T - 30.0, np.full(rod.n, 0.5))
    assert np.all(rod.relax_s[:, 0] > 10 * card.prony_lambda[0])  # colder and partly solid: slower
    assert np.allclose(rod.mod_s[:, -1], 0.0)        # 180 C: hard domains dissolved, the solid mode carries nothing
    card.apply(rod, np.full(rod.n, 373.15), np.full(rod.n, 0.5))
    assert np.allclose(rod.mod_s[:, -1], 0.5 * 0.6)  # 100 C: chi f(T), f = 0.6
