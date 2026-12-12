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
