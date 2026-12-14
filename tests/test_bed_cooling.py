"""Thread over a heated PEI-coated steel bed: bed conductance, warm air and radiant view, contacts between threads and
the neighbour halo (reports/Thread bed cooling on PEI steel.md)."""
import math
from pathlib import Path

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2 import thermal as th

ROOT = Path(__file__).resolve().parents[1]
R = 2.5e-4


def test_bed_and_strand_conductances_match_the_report():
    k_air = th.air_conductivity(0.5 * (473.15 + 328.15))
    assert th.constriction_half_width(R, 0.2, k_air) == pytest.approx(110e-6, rel=0.05)
    assert th.bed_line_conductance(R, 0.2, k_air, 1.5e-4, 0.22) == pytest.approx(0.28, abs=0.015)   # PEI film
    assert th.bed_line_conductance(R, 0.2, k_air, 7.5e-5, 0.22) == pytest.approx(0.32, abs=0.015)   # powder coat
    assert th.bed_line_conductance(R, 0.2, k_air, 0.0, 0.22) == pytest.approx(0.40, abs=0.015)      # bare steel
    assert th.strand_line_conductance(R, 0.2, th.air_conductivity(473.15)) == pytest.approx(0.2, abs=0.02)


@pytest.mark.parametrize("T_set,T_bs,l_c,T_free,T_lying", [(40, 38, 12, 31, 27), (60, 55, 10, 39, 30),
                                                           (80, 72, 9, 49, 34), (110, 97, 8, 63, 40)])
def test_printer_bed_surroundings_match_the_report(T_set, T_bs, l_c, T_free, T_lying):
    bed = th.PrinterBed(T_set=T_set + 273.15)
    assert bed.T_surface - 273.15 == pytest.approx(T_bs, abs=0.8)
    assert bed.air_decay_height * 1e3 == pytest.approx(l_c, abs=0.8)
    assert bed.air_temperature(0.0) - 273.15 == pytest.approx(25 + 0.85 * (T_set - 25))
    assert bed.air_temperature(0.1) - 273.15 == pytest.approx(25.0, abs=0.01)          # 10 cm up: room air
    T_free_, T_lying_ = bed.radiant_temperature(np.array([bed.VIEW_FREE, bed.VIEW_LYING])) - 273.15
    assert T_free_ == pytest.approx(T_free, abs=1.0) and T_lying_ == pytest.approx(T_lying, abs=1.0)


def lying_thread(n=5):
    x = np.zeros((n, 3))
    x[:, 0] = np.linspace(0.0, 4e-4, n)
    x[:, 2] = R
    ell = np.full(n, 1e-4)
    return x, ell


def cool(props, n, T0, h, t_end, **kw):
    """Uniform lying thread (no axial gradients): times its mean crosses 150 C and its temperature at t_end."""
    x, ell = lying_thread(n)
    st = th.ThermalState.uniform(n, T0, props=props)
    t, t150 = 0.0, None
    while t < t_end - 1e-12:
        th.step(st, x, np.full(n, R), ell, h, **kw)
        t += h
        if t150 is None and st.T_mean[n // 2] < 423.15:
            t150 = t
    return t150, st.T_mean[n // 2]


def test_a_thread_lying_on_a_60C_bed_cools_like_the_report_and_settles_at_the_bed_surface():
    """Landing at 215 C, the report expects 150 C after 0.7-0.8 s (simulator before: 1.0 s), settling near the bed
    surface rather than below it."""
    bed = th.PrinterBed(T_set=333.15)
    props = th.ThermalProps(density=1200.0, cp=1800.0, k=0.2, emissivity=0.9, T_air=298.15, T_room=298.15)
    n, h = 5, 2e-3
    k_air = th.air_conductivity(0.5 * (488.15 + bed.T_surface))
    G = th.bed_line_conductance(R, 0.2, k_air) * 1e-4
    kw = dict(exposed=np.full(n, 0.5), T_air=np.full(n, bed.air_temperature(R)),
              T_rad=np.full(n, bed.radiant_temperature(bed.VIEW_LYING)),
              bed_conductance=(np.arange(n), np.full(n, G), np.full(n, bed.T_surface)))
    t150, T_end = cool(props, n, 488.15, h, 20.0, **kw)
    assert 0.55 < t150 < 0.85
    assert T_end == pytest.approx(bed.T_surface, abs=1.0)


def test_exposed_fraction_and_local_surroundings_scale_the_loss():
    props = th.ThermalProps(density=1200.0, cp=1800.0, k=0.2, emissivity=0.0, T_air=300.0, h_override=50.0)
    n, h = 5, 1e-3
    _, T_full = cool(props, n, 480.0, h, 0.2)
    _, T_half = cool(props, n, 480.0, h, 0.2, exposed=np.full(n, 0.5))
    _, T_warm = cool(props, n, 480.0, h, 0.2, T_air=np.full(n, 480.0))
    tau = 1200.0 * 1800.0 * R / (2 * 50.0)
    assert 480.0 - T_full == pytest.approx(180.0 * (1 - math.exp(-0.2 / tau)), rel=0.01)
    assert 480.0 - T_half == pytest.approx(180.0 * (1 - math.exp(-0.1 / tau)), rel=0.01)
    assert T_warm == pytest.approx(480.0)


def line(x0, direction, n, step=5e-5):
    d = np.asarray(direction, dtype=float)
    d /= np.linalg.norm(d)
    return np.asarray(x0, dtype=float)[None, :] + step * np.arange(n)[:, None] * d[None, :]


def test_strand_contacts_find_one_nearest_partner_per_touching_passage():
    """One thread laid as three passages: two side by side, the third crossing both."""
    a = line([0, 0, 0], [1, 0, 0], 41)
    b = line([2e-3, 5e-4, 0], [-1, 0, 0], 41)            # beside a, 0.5 mm away (touching), run backwards
    c = line([1e-3, -1e-3, 5e-4], [0, 1, 0], 41)         # across both, lying on top
    x = np.concatenate([a, b, c])
    i, j, count = th.strand_contacts(x, 2 * R + 1e-5, 18)
    mid_a = 20                                           # x = 1 mm: touches b beside it and c on top
    assert count[mid_a] == 2
    assert count[5] == 1                                 # x = 0.25 mm: only b
    partners = j[i == mid_a]
    assert set(np.unique(partners // 41)) == {1, 2}
    # the nearest of b's vertices is the one straight across
    jb = partners[partners // 41 == 1][0]
    assert np.linalg.norm(x[jb] - x[mid_a]) == pytest.approx(5e-4, rel=1e-6)
    assert np.all(np.abs(i - j) > 18)


def test_neighbour_halo_reproduces_the_parallel_cylinder_view_factor():
    for d, exact in ((1e-3, 0.0814), (1.5e-3, 0.0538)):
        L = np.arange(-300, 301) * 5e-5
        x = np.concatenate([np.stack([L, 0 * L, 0 * L], 1), np.stack([L, 0 * L + d, 0 * L], 1)])
        m = L.size
        T = np.r_[np.full(m, 400.0), np.full(m, 350.0)]
        S, T_nb = th.neighbour_halo(x, np.full(2 * m, R), np.full(2 * m, 5e-5), T, 0.015, 18, 2 * R + 1e-5)
        assert S[m // 2] == pytest.approx(R / (math.pi * d), rel=0.01)
        assert S[m // 2] == pytest.approx(exact, rel=0.04)
        assert T_nb[m // 2] == pytest.approx(350.0)
    # a straight thread alone sees nothing of itself
    x = line([0, 0, 0], [1, 0, 0], 200)
    S, _ = th.neighbour_halo(x, np.full(200, R), np.full(200, 5e-5), np.full(200, 400.0), 3e-3, 18, 2 * R + 1e-5)
    assert np.allclose(S, 0.0, atol=1e-12)


def test_simulation_runs_with_either_thermal_model_and_rejects_others():
    from vtp2.nozzle import AnalyticNozzle
    from vtp2.simulation import VTPConfig, VTPSimulation
    material = str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml")
    T_end = {}
    for bc in ("printer", "legacy"):
        cfg = VTPConfig(material=material, thermal_bc=bc, T_bed=353.15)
        nozzle = AnalyticNozzle(position0=(0.0, 0.0, 1.5e-3), velocity=(9e-3, 0.0, 0.0), axis=(0, 0, -1), speed=0.03)
        sim = VTPSimulation(cfg, nozzle, verbose=False)
        sim.run(0.03)
        T_end[bc] = sim.thermal.T_mean.copy()
        assert np.all(np.isfinite(T_end[bc])) and np.all(T_end[bc] <= cfg.T_nozzle + 1e-9)
        if bc == "printer":
            assert sim.T_bed_sink == pytest.approx(353.15 - 0.15 * 55.0)
    with pytest.raises(ValueError):
        VTPSimulation(VTPConfig(material=material, thermal_bc="vacuum"),
                      AnalyticNozzle(position0=(0.0, 0.0, 1.5e-3), axis=(0, 0, -1), speed=0.03), verbose=False)
