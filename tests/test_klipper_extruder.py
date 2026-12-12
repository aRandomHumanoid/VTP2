"""M3 verification: dump decoding, kinematics, path reconstruction, extruder step response."""
import math

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.extruder import ExtruderModel, fit_first_order
from vtp2.klipper import AxisPath, KlipperNozzle, read_dump, toolhead_paths

CLOCK = 64_000_000


def steps_for(func, t_end, step_dist, dt=2e-6):
    """Step events of a commanded position func(t): a step fires when func crosses a half-step point."""
    t = np.arange(0.0, t_end, dt)
    p = func(t) / step_dist
    n = np.floor(p + 0.5)  # step index whose half-step band contains p
    change = np.nonzero(np.diff(n))[0]
    times, dirs = [], []
    for i in change:
        k = int(n[i + 1] - n[i])
        for _ in range(abs(k)):
            times.append(t[i + 1])
            dirs.append(1 if k > 0 else -1)
    return np.array(times), np.array(dirs)


def encode(oid, times, dirs, compress=False):
    """Write Klipper-style messages for step events (count=1 per message unless compress)."""
    lines = [f"config_stepper oid={oid} step_pin=P{oid} dir_pin=D{oid} invert_step=0 step_pulse_ticks=0",
             f"reset_step_clock oid={oid} clock=0"]
    clocks = np.round(times * CLOCK).astype(np.int64)
    last, cur_dir = 0, None
    for c, d in zip(clocks, dirs):
        if d != cur_dir:
            lines.append(f"set_next_step_dir oid={oid} dir={1 if d > 0 else 0}")
            cur_dir = d
        lines.append(f"queue_step oid={oid} interval={c - last} count=1 add=0")
        last = c
    return lines


def test_queue_step_semantics_with_add():
    lines = ["config_stepper oid=0 step_pin=PA0", "reset_step_clock oid=0 clock=1000",
             "set_next_step_dir oid=0 dir=1", "queue_step oid=0 interval=100 count=4 add=10",
             "set_next_step_dir oid=0 dir=0", "queue_step oid=0 interval=50 count=2 add=0"]
    st = read_dump(lines)[0]
    assert st.clocks == [1100, 1210, 1330, 1460, 1510, 1560]
    assert st.dirs == [1, 1, 1, 1, -1, -1]


def test_reconstructed_path_within_one_microstep():
    step = 0.0125  # mm: 40 mm/rev, 200 full steps, 16 microsteps
    f = lambda t: 2.0 * np.sin(2 * np.pi * 3.0 * t) + 5.0 * t  # wiggle on a drift, mm
    times, dirs = steps_for(f, 1.0, step)
    st = read_dump(encode(0, times, dirs))[0]
    t, s = st.times_positions(CLOCK)
    path = AxisPath(t, s, step)
    tq = np.linspace(0.05, 0.95, 2000)
    err = np.abs(path(tq) - f(tq))
    assert err.max() < step


def test_corexy_kinematics_and_nozzle():
    step = 0.0125
    fx = lambda t: 10.0 * t
    fy = lambda t: 1.0 * np.sin(2 * np.pi * 2 * t)
    fa = lambda t: fx(t) + fy(t)
    fb = lambda t: fx(t) - fy(t)
    ta, da = steps_for(fa, 1.0, step)
    tb, db = steps_for(fb, 1.0, step)
    lines = encode(0, ta, da) + encode(1, tb, db)
    steppers = read_dump(lines)
    from vtp2.klipper.replay import AxisStepper
    axes = {"stepper_x": AxisStepper("stepper_x", "P0", step), "stepper_y": AxisStepper("stepper_y", "P1", step)}
    paths = toolhead_paths(steppers, "corexy", axes, CLOCK)
    tq = np.linspace(0.05, 0.95, 500)
    assert np.max(np.abs(paths["x"](tq) - fx(tq))) < step
    assert np.max(np.abs(paths["y"](tq) - fy(tq))) < step
    nz = KlipperNozzle(paths, extruder_flow=lambda t: 1.0, swell_radius=0.3)
    assert nz.exit_speed(0.5) == pytest.approx(1.0 / (math.pi * 0.09))
    assert nz.position(0.5)[0] == pytest.approx(5.0, abs=step)


def test_extruder_step_response_is_first_order_with_predicted_tau():
    ex = ExtruderModel()
    tau = ex.time_constant()
    t = np.linspace(0, 10 * tau, 2001)
    rate = 0.5  # mm/s of filament from t = 0
    Q = ex.simulate(t, rate * t)
    Q_ss = rate * ex.area
    assert np.allclose(Q, Q_ss * (1 - np.exp(-t / tau)), atol=2e-3 * Q_ss)
    Q0, Q1, tau_fit = fit_first_order(t, Q)
    assert tau_fit == pytest.approx(tau, rel=0.01)


def test_slip_caps_the_pressure():
    ex = ExtruderModel(slip_force=20.0, nozzle_coeff=1.0)  # steady 12 mm^3/s would need 12 MPa > 8.3 MPa
    t = np.linspace(0, 5, 501)
    Q = ex.simulate(t, 5.0 * t)  # far more feed than the nozzle can pass at the slip force
    P_max = 20.0 / ex.area
    assert Q.max() == pytest.approx(float(ex.q_out(P_max)), rel=1e-6)
