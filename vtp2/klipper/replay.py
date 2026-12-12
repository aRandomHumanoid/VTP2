"""Klipper batch-mode replay: from a parsed micro-controller command dump to nozzle path and filament feed.

Pipeline (see the VTP2 design document, Klipper section):
  1. klippy.py printer.cfg -i part.gcode -o part.serial -v -d out/klipper.dict   (batch mode, WSL2)
  2. parsedump.py out/klipper.dict part.serial > part.txt
  3. read_dump(part.txt) -> per-stepper step times and directions (this module)
  4. kinematics -> axis positions at step events; smooth monotone interpolation through the
     half-step crossing points (Klipper schedules a step where the commanded position crosses the
     midpoint between step positions), giving x_n(t) and e(t) at any time.
"""
from __future__ import annotations

import configparser
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

_MSG = re.compile(r"^\s*(?:\S+:\s*)?([a-z_][a-z0-9_]*)\s+(.*)$")
_KV = re.compile(r"([a-z_][a-z0-9_]*)=(\S+)")


@dataclass
class StepperTrace:
    oid: int
    step_pin: str = ""
    clocks: list = field(default_factory=list)   # step event clocks (MCU ticks)
    dirs: list = field(default_factory=list)     # +1 / -1 per step event

    def times_positions(self, clock_freq, clock0=0):
        t = (np.asarray(self.clocks, dtype=np.float64) - clock0) / clock_freq
        steps = np.cumsum(np.asarray(self.dirs, dtype=np.int64))
        return t, steps


def parse_messages(lines):
    """Yield (name, {key: value}) for each decoded micro-controller message line."""
    for line in lines:
        m = _MSG.match(line)
        if not m:
            continue
        name, rest = m.group(1), m.group(2)
        kv = {k: v for k, v in _KV.findall(rest)}
        if kv:
            yield name, kv


def normalize_pin(pin):
    """Pin name without modifiers or chip prefix: '!gpiochip0/gpio20' -> 'gpio20', 'PF13' -> 'PF13'."""
    return pin.strip().lstrip("!^~").split("/")[-1]


def read_dump(lines):
    """Decode config_stepper, reset_step_clock, set_next_step_dir and queue_step into step events.

    queue_step semantics (Klipper stepper.c): the first step happens `interval` ticks after the previous
    step; each further step adds `add` to the interval before advancing.
    """
    steppers: dict[int, StepperTrace] = {}
    last_clock: dict[int, int] = {}
    direction: dict[int, int] = {}
    for name, kv in parse_messages(lines):
        if name == "config_stepper":
            oid = int(kv["oid"])
            steppers[oid] = StepperTrace(oid=oid, step_pin=normalize_pin(kv.get("step_pin", "")))
            last_clock[oid] = 0
            direction[oid] = 1
        elif name == "reset_step_clock":
            last_clock[int(kv["oid"])] = int(kv["clock"])
        elif name == "set_next_step_dir":
            direction[int(kv["oid"])] = 1 if int(kv["dir"]) else -1
        elif name == "queue_step":
            oid = int(kv["oid"])
            st = steppers.setdefault(oid, StepperTrace(oid=oid))
            interval, count, add = int(kv["interval"]), int(kv["count"]), int(kv["add"])
            clock = last_clock.get(oid, 0)
            d = direction.get(oid, 1)
            for _ in range(count):
                clock += interval
                st.clocks.append(clock)
                st.dirs.append(d)
                interval += add
            last_clock[oid] = clock
    return steppers


def clock_frequency(dict_path):
    d = json.loads(Path(dict_path).read_text())
    return float(d["config"]["CLOCK_FREQ"])


# ---------------------------------------------------------------- printer configuration

@dataclass
class AxisStepper:
    name: str
    step_pin: str
    step_distance: float   # mm per (micro)step
    invert_dir: bool = False


def read_printer_cfg(path):
    """Minimal Klipper printer.cfg reader: kinematics and per-stepper step distance."""
    cp = configparser.ConfigParser(inline_comment_prefixes=("#", ";"), strict=False, interpolation=None,
                                   delimiters=(":", "="))
    cp.read_string(Path(path).read_text(encoding="utf-8").split("#*#")[0])
    kin = cp.get("printer", "kinematics", fallback="cartesian").strip()
    axes = {}
    for sec in cp.sections():
        if not (sec.startswith("stepper_") or sec == "extruder"):
            continue
        s = cp[sec]
        if "step_pin" not in s:
            continue
        pin = s["step_pin"].strip()
        rot = float(s.get("rotation_distance"))
        full = int(s.get("full_steps_per_rotation", "200"))
        micro = int(s.get("microsteps"))
        gear = s.get("gear_ratio", None)
        ratio = 1.0
        if gear:
            for part in gear.split(","):
                a, b = part.split(":")
                ratio *= float(a) / float(b)
        dir_pin = s.get("dir_pin", "").strip()
        axes[sec] = AxisStepper(name=sec, step_pin=normalize_pin(pin),
                                step_distance=rot / (full * micro * ratio),
                                invert_dir=dir_pin.startswith("!"))
    return kin, axes


# ---------------------------------------------------------------- reconstruction


class AxisPath:
    """Commanded axis position from step events: steps happen at half-step crossings."""

    def __init__(self, t, steps, step_distance, p0=0.0):
        t = np.asarray(t, dtype=float)
        steps = np.asarray(steps, dtype=float)
        if t.size == 0:
            self._f = None
            self.p0 = p0
            return
        prev = np.concatenate([[0.0], steps[:-1]])
        mid = p0 + 0.5 * (prev + steps) * step_distance
        # keep strictly increasing times (simultaneous events can occur with compression rounding)
        keep = np.concatenate([[True], np.diff(t) > 0])
        self.t0, self.t1 = t[keep][0], t[keep][-1]
        self._f = PchipInterpolator(t[keep], mid[keep], extrapolate=False)
        self._d = self._f.derivative()
        self.p_start = p0
        self.p_end = p0 + steps[-1] * step_distance

    def __call__(self, t):
        if self._f is None:
            return np.full_like(np.asarray(t, float), self.p0)
        t = np.asarray(t, dtype=float)
        out = self._f(np.clip(t, self.t0, self.t1))
        out = np.where(t < self.t0, self.p_start, out)
        return np.where(t > self.t1, self.p_end, out)

    def velocity(self, t):
        if self._f is None:
            return np.zeros_like(np.asarray(t, float))
        t = np.asarray(t, dtype=float)
        v = self._d(np.clip(t, self.t0, self.t1))
        return np.where((t < self.t0) | (t > self.t1), 0.0, v)


def toolhead_paths(steppers, kin, axes, clock_freq, clock0=0, origin=(0.0, 0.0, 0.0)):
    """Map stepper step streams to x, y, z, e axis paths for cartesian or corexy kinematics."""
    by_pin = {normalize_pin(st.step_pin): st for st in steppers.values()}

    def path(sec, p0=0.0):
        ax = axes.get(sec)
        if ax is None or ax.step_pin not in by_pin:
            return None
        t, s = by_pin[ax.step_pin].times_positions(clock_freq, clock0)
        sign = -1.0 if ax.invert_dir else 1.0
        return AxisPath(t, sign * s, ax.step_distance, p0)

    px, py, pz, pe = path("stepper_x"), path("stepper_y"), path("stepper_z", origin[2]), path("extruder")
    if kin == "corexy":
        a, b = px, py  # stepper_x drives A, stepper_y drives B
        fx = lambda t: 0.5 * (a(t) + b(t)) + origin[0]
        fy = lambda t: 0.5 * (a(t) - b(t)) + origin[1]
        vx = lambda t: 0.5 * (a.velocity(t) + b.velocity(t))
        vy = lambda t: 0.5 * (a.velocity(t) - b.velocity(t))
    elif kin == "cartesian":
        fx = lambda t: px(t) + origin[0]
        fy = lambda t: py(t) + origin[1]
        vx, vy = px.velocity, py.velocity
    else:
        raise NotImplementedError(f"kinematics {kin}")
    return dict(x=fx, y=fy, z=pz, e=pe, vx=vx, vy=vy, vz=pz.velocity if pz else None)


def align_to_final_position(steppers, kin, axes, clock_freq, final_xyz, clock0=0):
    """Toolhead paths whose coordinates are set so the last commanded position equals final_xyz.

    Batch mode cannot sense endstops, so homing moves run their full length and absolute step counts
    carry no position reference. Aligning on a known position (here the end of the print) restores it.
    """
    raw = toolhead_paths(steppers, kin, axes, clock_freq, clock0)
    t_end = max(max(st.clocks) for st in steppers.values() if st.clocks) / clock_freq + 1.0
    fx, fy = float(raw["x"](t_end)), float(raw["y"](t_end))
    fz = float(raw["z"](t_end)) if raw["z"] is not None else 0.0
    origin = (final_xyz[0] - fx, final_xyz[1] - fy, 0.0)
    paths = toolhead_paths(steppers, kin, axes, clock_freq, clock0, origin=origin)
    if raw["z"] is not None:
        dz = final_xyz[2] - fz
        z_raw = raw["z"]
        paths["z"] = lambda t, z_raw=z_raw, dz=dz: z_raw(t) + dz
        paths["vz"] = z_raw.velocity
    return paths


class KlipperNozzle:
    """Nozzle trajectory from a Klipper replay, with exit speed from an extruder model (vtp2.extruder)."""

    def __init__(self, paths, extruder_flow, swell_radius, nozzle_offset=(0.0, 0.0, 0.0), t_shift=0.0):
        self.paths = paths
        self.flow = extruder_flow          # callable t -> volumetric flow out of the nozzle (mm^3/s)
        self.r_swell = float(swell_radius)
        self.offset = np.asarray(nozzle_offset, float)
        self.t_shift = float(t_shift)

    def position(self, t):
        t = t + self.t_shift
        p = self.paths
        z = p["z"](t) if p["z"] is not None else 0.0
        return np.array([float(p["x"](t)), float(p["y"](t)), float(z)]) + self.offset

    def nozzle_velocity(self, t):
        t = t + self.t_shift
        p = self.paths
        vz = float(p["vz"](t)) if p["vz"] is not None else 0.0
        return np.array([float(p["vx"](t)), float(p["vy"](t)), vz])

    def direction(self, t):
        return np.array([0.0, 0.0, -1.0])

    def exit_speed(self, t):
        return float(self.flow(t + self.t_shift)) / (np.pi * self.r_swell**2)
