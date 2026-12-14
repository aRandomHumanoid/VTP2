"""M5 verification: the active-set rule."""
import numpy as np

import vtp2  # noqa: F401
from vtp2.active_set import static_vertices


def test_cold_slow_far_thread_is_static_and_neighbours_of_moving_thread_are_not():
    n = 100
    x = np.zeros((n, 3))
    x[:, 0] = np.arange(n) * 1e-4
    v = np.zeros((n, 3))
    chi = np.ones(n)
    chi[90:] = 0.0                 # warm end
    v[50, 1] = 1e-2                # a moving vertex in the middle
    m = static_vertices(x, v, chi, protected=None, chi_min=0.95, speed_max=1e-4, reach=5e-4)
    assert m[0] and m[30]                          # cold, slow, far: static
    assert not m[50] and not m[48] and not m[53]   # moving, or within reach of moving thread
    assert not m[95] and not m[87]                 # warm, or within reach of warm thread


def test_protected_vertices_stay_dynamic():
    n = 10
    x = np.zeros((n, 3)); x[:, 0] = np.arange(n)
    m = static_vertices(x, np.zeros((n, 3)), np.ones(n), protected=np.array([8, 9]), reach=0.5)
    assert not m[8] and not m[9] and m[0]


def test_settled_laid_thread_freezes_without_being_solid():
    """A slowly solidifying melt never reaches chi_min in a print; settled thread (the driver's anchored, cooled,
    resting test) may still freeze, but only far from moving material and never when merely slow."""
    n = 40
    x = np.zeros((n, 3)); x[:, 0] = np.arange(n) * 1e-4
    v = np.zeros((n, 3)); v[30:, 0] = 1e-2               # the last ten vertices still move
    chi = np.zeros(n)                                    # melt: never solid
    settled = np.zeros(n, dtype=bool); settled[:25] = True
    m = static_vertices(x, v, chi, protected=None, chi_min=0.95, speed_max=1e-4, reach=5e-4, settled=settled)
    assert m[:20].all()                                  # settled and at least reach from any unsettled thread
    assert not m[21:].any()                              # within reach of unsettled thread (even resting), or unsettled
    assert not static_vertices(x, v, chi, reach=5e-4).any()   # without the settled route nothing freezes


def test_resting_cold_thread_does_not_keep_settled_thread_live():
    """Only moving or hot thread (the movers) keeps its neighbourhood dynamic."""
    n = 40
    x = np.zeros((n, 3)); x[:, 0] = np.arange(n) * 1e-4
    v = np.zeros((n, 3))
    settled = np.zeros(n, dtype=bool); settled[::2] = True     # anchored vertices alternate with resting loops
    movers = np.zeros(n, dtype=bool); movers[35:] = True       # only the far end is moving or hot
    m = static_vertices(x, v, np.zeros(n), reach=5e-4, settled=settled, movers=movers)
    assert m[:30:2].all() and not m[1::2].any()                # settled ones freeze; resting loops stay dynamic
    assert not m[31:].any()                                    # within reach of the movers
    assert not static_vertices(x, v, np.zeros(n), reach=5e-4, settled=settled).any()  # old rule: nothing freezes
