"""Stop-and-go nozzle: travel pauses while extrusion continues."""
import numpy as np

from vtp2.nozzle import AnalyticNozzle, PausingNozzle
from vtp2.viewer import _nozzle_title


def _nozzle(**kw):
    base = dict(position0=(0.0, 0.0, 3e-3), velocity=(0.012, 0.0, 0.0), axis=(0, 0, -1), speed=0.03, period=0.3,
                pause_fraction=0.5)
    base.update(kw)
    return PausingNozzle(**base)


def test_moves_then_stands_still_each_period():
    n = _nozzle()
    assert np.allclose(n.position(0.1), [1.2e-3, 0.0, 3e-3])
    assert np.allclose(n.position(0.15), n.position(0.29))          # paused for the second half of the period
    assert np.allclose(n.nozzle_velocity(0.05), [0.012, 0, 0])
    assert np.allclose(n.nozzle_velocity(0.2), 0.0)
    assert np.allclose(n.position(0.45), [3.6e-3, 0.0, 3e-3])      # second period's travel continues from the stop


def test_average_speed_matches_steady_nozzle_and_extrusion_never_stops():
    n = _nozzle(pause_fraction=0.25, velocity=(0.008, 0.0, 0.0))
    steady = AnalyticNozzle(position0=(0.0, 0.0, 3e-3), velocity=(0.006, 0.0, 0.0), speed=0.03)
    for t in (0.3, 0.9, 3.0):                                       # whole periods: same place as the steady nozzle
        assert np.allclose(n.position(t), steady.position(t))
    assert all(n.exit_speed(t) == 0.03 for t in np.linspace(0, 1, 23))
    assert np.allclose(n.direction(0.2), [0, 0, -1])


def test_viewer_title_names_the_stop_and_go_motion():
    title = _nozzle_title(repr(_nozzle()))
    assert title.startswith("Stop-and-go line") and "300 ms" in title and "50%" in title
