"""Whole-rod anchor checks, coarse and fast (the full set is cases/bed_anchor_checks.py)."""
import math

import pytest

from vtp2.bed_checks import Strip, dead_load, kendall_force, peeled_on

# nothing holds the strip's rigid twist about its own axis: harmless, but the sparse solver says so
pytestmark = pytest.mark.filterwarnings("ignore:Matrix is exactly singular")
S = Strip(h0=1e-4)


@pytest.mark.parametrize("theta,factor,expect", [(90, 0.85, False), (90, 1.15, True), (30, 0.85, False), (30, 1.2, True)])
def test_a_dead_load_peels_the_bond_on_only_above_the_kendall_force(theta, factor, expect):
    """F (1 - cos theta) + F^2 / (2 EA) = G b, the stretch term included (at 30 degrees it lowers the force 22%)."""
    F = factor * kendall_force(math.radians(theta), S.E * S.A, S.Gb)
    r = dead_load(theta, F, S, n_bond=60, arm=3e-3, ramp=30, hold=110)
    assert peeled_on(r, S) is expect
    assert r["unconverged"] == 0


@pytest.mark.parametrize("factor,expect", [(0.9, False), (1.1, True)])
def test_a_short_lap_joint_fails_at_strength_times_area(factor, expect):
    n = 5
    F = factor * S.tau * S.width * (n - 0.5) * S.h0     # the end anchor has half a vertex length
    r = dead_load(0, F, S, n_bond=n, arm=1e-3, ramp=30, hold=60)
    assert r["gone"] is expect
