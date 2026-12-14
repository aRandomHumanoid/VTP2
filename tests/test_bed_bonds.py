"""Bed anchors: formation at the thread's skin temperature, cohesive damage, wetting, contact spreading."""
from pathlib import Path

import numpy as np
import pytest

from vtp2.contact import BedBonds
from vtp2.contact.bed_bonds import hopper_rate, jkr_half_width, mixed_mode_bilinear

ROOT = Path(__file__).resolve().parents[1]
R = 2.5e-4
DHAT = 5e-6
T_TACK, T_FREEZE, T_BED = 423.15, 423.15, 333.15


def _line(n=10, z=R + 0.5 * DHAT):
    """A straight thread lying on the bed (surface half a barrier range above it)."""
    s = np.arange(n) * 5e-5
    return np.stack([s, np.zeros(n), np.full(n, z)], axis=1)


def _one_bond(k=100.0, w=1.0, sigma=1e5, W=0.08, G=10.0, molten="peel"):
    """One anchor; returns it and its anchor point (the vertex at the barrier's outer edge, unloaded)."""
    b = BedBonds(sigma=sigma, W=W, G_mature=G, width=3e-5, molten=molten)
    x = _line(1)
    b.detect(x, np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, k)
    b.w[:] = w
    return b, b.p.copy()


def test_only_hot_vertices_in_contact_anchor():
    b = BedBonds()
    x = _line(6)
    x[5, 2] += 1e-3                                  # lifted off the bed
    T = np.array([480.0, 480.0, 400.0, 480.0, 480.0, 480.0])  # vertex 2 touches down cold
    eligible = np.ones(6, dtype=bool)
    eligible[4] = False
    assert b.detect(x, np.full(6, R), T, T_TACK, DHAT, 100.0, eligible=eligible) == 3
    assert sorted(b.a.tolist()) == [0, 1, 3]
    np.testing.assert_allclose(b.p[:, :2], x[[0, 1, 3], :2])  # anchored where they are in the bed plane
    np.testing.assert_allclose(b.p[:, 2], R + DHAT)          # normally at the barrier's outer edge
    assert b.detect(x, np.full(6, R), T, T_TACK, DHAT, 100.0, eligible=eligible) == 0  # no duplicates
    assert b.energy(x) == 0.0                                # no preload


def test_the_barriers_own_push_does_not_load_an_anchor():
    """Within its range the barrier pushes a vertex up; the anchor must not hold against that push."""
    b = BedBonds()
    x = _line(1, z=R + 0.1 * DHAT)                   # pressed deep into the barrier range
    b.detect(x, np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 100.0)
    for z in (R + 0.1 * DHAT, R + 0.9 * DHAT, R + DHAT):   # rising back through the range: no tension
        g, _ = b.gradient_hessian(np.array([[x[0, 0], 0.0, z]]))
        assert np.all(g == 0.0)
    g, _ = b.gradient_hessian(np.array([[x[0, 0], 0.0, R + DHAT + 1e-6]]))
    assert g[2] == pytest.approx(100.0 * 1e-6)       # lifting off engages it


def test_gradient_and_hessian_match_finite_differences():
    rng = np.random.default_rng(2)
    b = BedBonds()
    x = _line(8)
    b.detect(x, np.full(8, R), np.full(8, 480.0), T_TACK, DHAT, np.linspace(50.0, 120.0, 8))
    b.D[:] = np.linspace(0.0, 0.7, 8)
    x1 = x + 2e-6 * rng.standard_normal(x.shape)
    x1[::2, 2] = x[::2, 2] + 3e-6                    # some in tension, some pushed in (normal term off)
    x1[1::2, 2] = x[1::2, 2] - 3e-6
    g, H = b.gradient_hessian(x1)
    q, eps = x1.ravel(), 1e-10
    for idx in range(q.size):
        dq = np.zeros_like(q)
        dq[idx] = eps
        fd = (b.energy((q + dq).reshape(-1, 3)) - b.energy((q - dq).reshape(-1, 3))) / (2 * eps)
        assert abs(fd - g[idx]) < 1e-6 * max(1e-6, abs(g[idx]))
        gp, _ = b.gradient_hessian((q + dq).reshape(-1, 3))
        gm, _ = b.gradient_hessian((q - dq).reshape(-1, 3))
        np.testing.assert_allclose((gp - gm) / (2 * eps), H[:, idx].toarray().ravel(), rtol=1e-6, atol=1e-6)


def test_anchor_resists_sliding_and_lifting_but_not_pushing_in():
    b, x = _one_bond(k=100.0)
    for d, expect in (((1e-6, 0, 0), 1e-4), ((0, 1e-6, 0), 1e-4), ((0, 0, 1e-6), 1e-4), ((0, 0, -1e-6), 0.0)):
        g, _ = b.gradient_hessian(x + np.array(d))
        assert np.linalg.norm(g) == pytest.approx(expect)


@pytest.mark.parametrize("mode", ["shear", "peel"])
def test_pure_mode_follows_the_bilinear_law_and_dissipates_G_times_area(mode):
    k, sigma, G = 100.0, 1e5, 10.0
    b, x0 = _one_bond(k=k, sigma=sigma, G=G)
    ell = np.full(1, 5e-5)
    A = b.area(ell)[0]                                # 1.5e-9 m^2
    Fcap, d0, df = sigma * A, sigma * A / k, 2 * G / sigma
    T = np.full(1, T_BED)                             # cooled: mature peel energy
    axis = np.array([1.0, 0, 0]) if mode == "shear" else np.array([0, 0, 1.0])
    work, peak, prev_F, prev_d = 0.0, 0.0, 0.0, 0.0
    for d in np.linspace(0.0, 1.2 * df, 4000)[1:]:
        if not len(b):
            break
        x = x0 + d * axis
        b.update_damage(x, ell, T, T_FREEZE, T_BED)
        if not len(b):
            F = 0.0
        else:
            Fn, Ft = b.forces(x)
            F = Ft[0] if mode == "shear" else Fn[0]
        peak = max(peak, F)
        work += 0.5 * (F + prev_F) * (d - prev_d)
        prev_F, prev_d = F, d
    assert not len(b) and b.broken == 1
    assert peak == pytest.approx(Fcap, rel=2e-3)
    assert work == pytest.approx(G * A, rel=5e-3)
    assert prev_d == pytest.approx(df, rel=1e-3)
    assert d0 < 1e-2 * df


def test_mixed_mode_onset_is_quadratic_in_the_two_forces():
    k, Fn_cap, Ft_cap = 100.0, 1e-4, 2e-4
    for angle in np.linspace(0.05, 1.5, 7):
        dn, dt = np.cos(angle), np.sin(angle)
        _, d0, _ = mixed_mode_bilinear(dn, dt, k, Fn_cap, Ft_cap, 1e-9, 1e-9)
        Fn, Ft = k * d0 * dn, k * d0 * dt
        assert (Fn / Fn_cap) ** 2 + (Ft / Ft_cap) ** 2 == pytest.approx(1.0)


def test_pushing_in_never_damages_and_a_molten_contact_can_be_made_unbreakable():
    b, x = _one_bond(k=100.0)
    b.update_damage(x + np.array([0, 0, -1e-3]), np.full(1, 5e-5), np.full(1, T_BED), T_FREEZE, T_BED)
    assert b.D[0] == 0.0
    b, x = _one_bond(k=100.0, molten="hold")
    b.update_damage(x + np.array([0, 0, 1e-3]), np.full(1, 5e-5), np.full(1, 480.0), T_FREEZE, T_BED)
    assert len(b) == 1 and b.D[0] == 0.0             # molten: holds
    b.update_damage(x + np.array([0, 0, 1e-3]), np.full(1, 5e-5), np.full(1, T_BED), T_FREEZE, T_BED)
    assert len(b) == 0                               # frozen: 1 mm is far past final failure


def test_damage_never_heals():
    b, x = _one_bond(k=100.0, G=10.0)
    ell, T = np.full(1, 5e-5), np.full(1, T_BED)
    b.update_damage(x + np.array([10e-6, 0, 0]), ell, T, T_FREEZE, T_BED)
    D = b.D[0]
    assert 0.0 < D < 1.0
    b.update_damage(x, ell, T, T_FREEZE, T_BED)
    assert b.D[0] == D


def test_peel_energy_rises_from_the_work_of_adhesion_as_the_skin_cools():
    b, _ = _one_bond(W=0.08, G=10.0)
    for T, G in ((480.0, 0.08), (T_FREEZE, 0.08), (T_BED, 10.0), (0.5 * (T_FREEZE + T_BED), 0.5 * (0.08 + 10.0))):
        assert b.peel_energy(np.full(1, T), T_FREEZE, T_BED)[0] == pytest.approx(G)


def test_wetting_fills_the_roughness_on_eta_lambda_over_gamma_and_stops_when_cold():
    b = BedBonds(roughness=3e-7)
    x = _line(2)
    b.detect(x, np.full(2, R), np.full(2, 480.0), T_TACK, DHAT, 100.0)
    eta, gamma = np.full(2, 3.7e3), 0.03
    tau_w = 3.7e3 * 3e-7 / gamma                      # 37 ms
    h = 1e-3
    for _ in range(37):
        b.wet(h, x, np.full(2, R), DHAT, np.array([480.0, 400.0]), eta, gamma, T_FREEZE)
    assert b.w[0] == pytest.approx(1.0 - np.exp(-37e-3 / tau_w), rel=1e-9)
    assert b.w[1] == 0.0                              # skin below the freeze temperature: no wetting


def test_hopper_spreading_matches_the_reports_table():
    """Contact half-width at constant temperature, capillary only, R = 0.25 mm, 90 degrees (report Table 5)."""
    for eta, t_end, a_ref in ((1e3, 0.1, 6.2e-6), (1e3, 1.0, 43e-6), (1e4, 1.0, 6.2e-6)):
        a, t, dt = 1e-8, 0.0, t_end / 20000
        while t < t_end - 1e-12:
            a += dt * hopper_rate(a + 0.5 * dt * hopper_rate(a, R, 0.03, eta), R, 0.03, eta)
            t += dt
        assert a == pytest.approx(a_ref, rel=0.08)


def test_spreading_freezes_and_is_floored_at_the_rubbers_JKR_width():
    a0 = jkr_half_width(0.08, R, 16e6)
    assert a0 == pytest.approx(14.7e-6, rel=0.02)
    b = BedBonds(grow_width=True)
    x = _line(2)
    b.detect(x, np.full(2, R), np.full(2, 480.0), T_TACK, DHAT, 100.0)
    eta = np.array([1e3, 1e6])                        # vertex 1 is already frozen
    for _ in range(100):
        b.spread(1e-3, R, 0.03, eta, np.zeros(2), np.full(2, 480.0), 3.7e5, a0)
    assert 1e-6 < b.half_width[0] < a0               # still spreading after 0.1 s
    assert b.half_width[1] == pytest.approx(a0)
    assert b.contact_width()[1] == pytest.approx(2 * a0)


def test_a_heavy_load_never_spreads_the_contact_past_its_equilibrium_width():
    b = BedBonds(grow_width=True)
    x = _line(1)
    b.detect(x, np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 100.0)
    for _ in range(200):                              # 400 N/m: a compressed viscous thread pressing into the bed
        b.spread(1e-3, R, 0.03, np.full(1, 3.7e3), np.full(1, 400.0), np.full(1, 480.0), 3.7e5, 1.5e-5)
    assert b.half_width[0] == pytest.approx(np.sqrt(2.0) * R)


def _card():
    from vtp2.material import MaterialCard
    return MaterialCard.load(ROOT / "materials" / "ninjaflex85a_placeholder.yaml")


def _report_card():
    """The card with the melt spectrum reports/TPU melt relaxation and green strength.md computed its tables with (the
    earlier placeholder's 2e5, 5e4, 1e4, 2e3 Pa at 1 ms to 1 s), so those tables stay a check on the stress rule
    whatever spectrum the card now holds."""
    c = _card()
    c.prony_G = np.array([2e5, 5e4, 1e4, 2e3])
    c.prony_lambda = np.array([1e-3, 1e-2, 1e-1, 1.0])
    return c


def test_melt_moduli_have_the_maxwell_limits():
    c = _card()
    Gp, Gpp = c.melt_moduli(np.array([483.15]), np.array([1e-4]))
    assert Gpp[0] == pytest.approx(c.zero_shear_viscosity * 1e-4, rel=1e-3)   # viscous: G'' = eta0 omega
    assert Gp[0] < 1e-3 * Gpp[0]
    Gp, _ = c.melt_moduli(np.array([483.15]), np.array([1e7]))
    assert Gp[0] == pytest.approx(np.sum(c.prony_G), rel=1e-3)                # elastic plateau


def _switch_temperature(rate, G0=0.08):
    """Skin temperature (C) where s_int = s_coh for one wetted anchor (bisection), with the report's spectrum."""
    c = _report_card()
    b = BedBonds(W=G0, width=3e-5)
    b.detect(_line(1), np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 100.0)
    lo, hi = 380.0, 560.0                              # K: peels when cool, draws when hot
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        s_int, s_coh, _ = b.mode_stresses(np.full(1, mid), np.full(1, rate), c.melt_moduli)
        lo, hi = (mid, hi) if s_int[0] < s_coh[0] else (lo, mid)
    return 0.5 * (lo + hi) - 273.15


@pytest.mark.parametrize("rate,T_report", [(1.0, 170.0), (10.0, 200.0), (100.0, 233.0)])
def test_the_mode_switch_sits_where_the_report_puts_it(rate, T_report):
    """reports/TPU melt relaxation and green strength.md, Table 2, G0 = 0.08 J/m^2, a = 15 um, that report's spectrum."""
    assert _switch_temperature(rate) == pytest.approx(T_report, abs=4.0)


def test_hot_slow_contacts_draw_and_cool_fast_ones_peel():
    c = _card()
    for T, rate, expect in ((483.15, 1.0, 2), (428.15, 100.0, 1)):          # 210 C at 1/s; 155 C at 100/s
        b = BedBonds(W=0.08, width=3e-5)
        b.detect(_line(1), np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 5e4)
        b.w[:] = 1.0
        b.update_damage(b.p.copy(), np.full(1, 5e-5), np.full(1, T), T_FREEZE, T_BED, rate=np.full(1, rate),
                        moduli=c.melt_moduli)
        assert b.mode[0] == expect


def test_a_drawing_anchor_yields_at_the_melt_stress_and_lets_go_after_its_string():
    c = _card()
    b = BedBonds(W=0.08, width=3e-5, eps_s=3.0)
    b.detect(_line(1), np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 5e4)
    b.w[:] = 1.0
    ell, T, rate = np.full(1, 5e-5), np.full(1, 483.15), np.full(1, 1.0)
    _, s_coh, _ = b.mode_stresses(T, rate, c.melt_moduli)
    cap = s_coh[0] * b.area(ell)[0]
    z = b.p[0, 2]
    a_half = 1.5e-5
    for k in range(1, 4000):
        x = np.array([[b.p[0, 0], 0.0, z + 1e-6 * k]]) if len(b) else None
        if x is None:
            break
        b.update_damage(x, ell, T, T_FREEZE, T_BED, rate=rate, moduli=c.melt_moduli)
        if len(b):
            assert b.mode[0] == 2 and b.D[0] == 0.0
            assert b.forces(x)[0][0] <= cap * (1 + 1e-9)          # never more than the melt's yield force
            last_S = b.S[0]
    assert not len(b) and b.drawn_off == 1 and b.broken_molten == 0
    assert np.log1p(last_S / a_half) == pytest.approx(3.0, abs=0.02)   # released at a Hencky strain of 3


def test_the_mode_is_latched_inside_its_band():
    b = BedBonds(W=0.08, width=3e-5, band=1.2)
    b.detect(_line(1), np.full(1, R), np.full(1, 480.0), T_TACK, DHAT, 5e4)
    b.w[:] = 1.0
    for ratio, expect in ((0.5, 1), (1.1, 1), (1.3, 2), (0.9, 2), (0.7, 1)):
        fake = lambda T, w, r=ratio: (np.full(1, 1e3), np.full(1, 1e3))  # tan d = 1, |G*| = 1414 Pa
        s_int0 = np.sqrt(3 * 1e3 * 0.08 * 2 / 1.5e-5)
        b.W = 0.08 * (ratio * np.hypot(1e3, 1e3) / s_int0) ** 2           # tune G0 so s_int / s_coh = ratio
        b.update_damage(b.p.copy(), np.full(1, 5e-5), np.full(1, 483.15), T_FREEZE, T_BED, rate=np.ones(1),
                        moduli=fake)
        assert b.mode[0] == expect


def test_remeshing_keeps_anchors_on_their_vertices():
    b = BedBonds()
    x = _line(6)
    b.detect(x, np.full(6, R), np.full(6, 480.0), T_TACK, DHAT, 100.0)
    b.remap_split(2)
    assert b.a.tolist() == [0, 1, 2, 4, 5, 6]
    b.remap_merge(4)
    assert b.a.tolist() == [0, 1, 2, 4, 5]
    b.remap_insert_before_last(6)
    assert b.a.tolist() == [0, 1, 2, 4, 6]


def test_driver_anchors_landed_thread_and_it_stays_put():
    """A short stationary-nozzle run: thread that lands is anchored and anchored vertices do not slide."""
    from vtp2.nozzle import AnalyticNozzle
    from vtp2.simulation import VTPConfig, VTPSimulation
    cfg = VTPConfig(material=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"), thread_radius=R)
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, 1.5e-3), velocity=(0.009, 0.0, 0.0), axis=(0, 0, -1), speed=0.03)
    sim = VTPSimulation(cfg, nozzle, out=None, verbose=False)
    for _ in range(160):
        sim.step()
    intact = sim.bed.D < 0.5                          # a contact that peeling has damaged softens in every direction
    assert np.count_nonzero(intact) > 3
    slide = np.linalg.norm(sim.rod.x[sim.bed.a, :2] - sim.bed.p[:, :2], axis=1)
    assert np.max(slide[intact]) < 1e-6               # intact anchors have not slid by even a micron
    s = sim.summary(0.0)
    assert s["bed_anchors"] == len(sim.bed) and s["bed_anchors_formed"] >= len(sim.bed)
