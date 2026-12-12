"""M3 verification on a genuine Klipper batch-mode dump (cases/klipper_sample, Klipper 9ef7a5b).

The sample is a CoreXY printer with MZV input shaping and pressure advance, printing a 40-move wiggle
(Y alternating 50/51 mm while X advances 0.5 mm per move) and a final move to X100 Y60.
"""
import re
from pathlib import Path

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.klipper import align_to_final_position, clock_frequency, read_dump, read_printer_cfg

SAMPLE = Path(__file__).resolve().parents[1] / "cases" / "klipper_sample"


@pytest.fixture(scope="module")
def replay():
    lines = (SAMPLE / "test.txt").read_text().splitlines()
    steppers = read_dump(lines)
    kin, axes = read_printer_cfg(SAMPLE / "printer.cfg")
    f = clock_frequency(SAMPLE / "klipper.dict")
    paths = align_to_final_position(steppers, kin, axes, f, final_xyz=(100.0, 60.0, 1.0))
    return steppers, kin, axes, f, paths


def wiggle_corners():
    pts = []
    for line in (SAMPLE / "test.gcode").read_text().splitlines():
        m = re.match(r"G1 X([\d.]+) Y([\d.]+) E0\.4", line)
        if m:
            pts.append((float(m.group(1)), float(m.group(2))))
    return np.array(pts)


def test_reader_finds_the_four_steppers_and_total_print_time(replay):
    steppers, kin, axes, f, _ = replay
    assert kin == "corexy"
    used = {st.step_pin for st in steppers.values() if st.clocks}
    assert {axes[k].step_pin for k in ("stepper_x", "stepper_y", "stepper_z", "extruder")} <= used
    t_last = max(max(st.clocks) for st in steppers.values() if st.clocks) / f
    # klippy reported "print time 25.218s" (end of the planned moves); input shaping and pressure-advance
    # smoothing (40 ms window) spread the last steps slightly past it
    assert 25.218 <= t_last <= 25.218 + 0.04


def test_extruder_feed_matches_the_gcode(replay):
    _, _, _, _, paths = replay
    e = paths["e"]
    assert e(30.0) - e(0.0) == pytest.approx(0.4 * 40 + 5.0, abs=0.01)  # 21 mm of filament


def test_wiggle_path_passes_every_commanded_corner(replay):
    """Square-corner velocity and input shaping round the corners; the path must still pass close to each."""
    _, _, _, _, paths = replay
    t = np.linspace(0.0, 25.3, 400000)
    x, y = paths["x"](t), paths["y"](t)
    corners = wiggle_corners()
    d = np.min(np.hypot(x[None, :] - corners[:, 0:1], y[None, :] - corners[:, 1:2]), axis=1)
    assert d.max() < 0.35
    sel = (x > 50.2) & (x < 69.8) & (np.abs(y - 50.5) < 3)  # the wiggle, not the homing pass
    assert y[sel].min() > 49.85 and y[sel].max() < 51.15  # shaping smooths, never overshoots far
