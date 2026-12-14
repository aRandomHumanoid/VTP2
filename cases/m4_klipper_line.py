"""The M4 line and a lift-off test, with nozzle motion and flow from the real Klipper planner.

G-code (cases/klipper_line/*.gcode) -> Klipper batch mode (Klipper 9ef7a5b, the sample printer.cfg) -> step dump
(*.txt) -> CoreXY nozzle path and filament feed (pressure advance included) -> extruder model -> exit speed ->
VTP simulation from the moment extrusion starts at X50 Y50.

    line.gcode     nozzle 1.5 mm up, 9 mm/s along X, 30 mm/s out of a 0.5 mm thread (the M4 case, V* = 0.3)
    liftoff.gcode  5 mm of that line, a 0.2 s pause, then the nozzle lifts 4.5 mm at 20 mm/s, pulling the hanging
                   thread up on the contacts it has just made (does a molten contact peel or string?)

Usage:
    python cases/m4_klipper_line.py --program line --time 1.0
    python cases/m4_klipper_line.py --program liftoff --time 1.1 --bed-molten hold
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import vtp2  # noqa: F401
from vtp2.extruder import ExtruderModel
from vtp2.klipper import KlipperNozzle, align_to_final_position, clock_frequency, read_dump, read_printer_cfg
from vtp2.simulation import VTPConfig, VTPSimulation

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = ROOT / "cases" / "klipper_line"


class SINozzle:
    """Wraps a nozzle whose positions are in mm and exit speed in mm/s; reports SI units, time from t0."""

    def __init__(self, nz, t0, name):
        self.nz, self.t0, self.name = nz, t0, name

    def position(self, t):
        return 1e-3 * self.nz.position(self.t0 + t)

    def nozzle_velocity(self, t):
        return 1e-3 * self.nz.nozzle_velocity(self.t0 + t)

    def direction(self, t):
        return self.nz.direction(self.t0 + t)

    def exit_speed(self, t):
        return 1e-3 * self.nz.exit_speed(self.t0 + t)

    def __repr__(self):
        return f"KlipperReplay({self.name}, t0={self.t0:.4f} s)"


def build_nozzle(program, swell_radius_mm=0.25):
    steppers = read_dump((SAMPLE / f"{program}.txt").read_text().splitlines())
    kin, axes = read_printer_cfg(SAMPLE / "printer.cfg")
    f = clock_frequency(SAMPLE / "klipper.dict")
    paths = align_to_final_position(steppers, kin, axes, f, final_xyz=(100.0, 60.0, 10.0))
    t = np.linspace(0.0, 40.0, 400001)
    x, y, z, e = paths["x"](t), paths["y"](t), paths["z"](t), paths["e"](t)
    Q = ExtruderModel().simulate(t, e)  # mm^3/s out of the nozzle
    flow = lambda tq: float(np.interp(tq, t, Q))
    nz = KlipperNozzle(paths, flow, swell_radius_mm)
    at = (np.abs(x - 50.0) < 0.02) & (np.abs(y - 50.0) < 0.02) & (np.abs(z - 1.5) < 0.01)
    i_arrive = int(np.argmax(at))
    i0 = i_arrive + int(np.argmax(Q[i_arrive:] > 0.02 * Q.max()))  # extrusion starts after the dwell
    return nz, float(t[i0]), (t, x, y, z, e, Q)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--program", choices=["line", "liftoff"], default="line")
    ap.add_argument("--time", type=float, default=1.0)
    ap.add_argument("--bed-molten", choices=["mode", "peel", "hold"], default="mode")
    ap.add_argument("--bed-g0", type=float, default=None, help="fresh-contact adhesion energy G0, J/m^2 (default: card)")
    ap.add_argument("--material", type=str, default=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"))
    ap.add_argument("--bed-temp", type=float, default=60.0,
                    help="bed set temperature, C (PEI-coated steel; the surface runs about 15%% of the way to room "
                         "temperature below it)")
    ap.add_argument("--out", type=str, default=None)
    a = ap.parse_args()
    nz, t0, (t, x, y, z, e, Q) = build_nozzle(a.program)
    nozzle = SINozzle(nz, t0, a.program)
    cfg = VTPConfig(material=a.material, bed_molten=a.bed_molten, bed_g0=a.bed_g0, T_bed=a.bed_temp + 273.15)
    C_max = max(nozzle.exit_speed(s) for s in np.linspace(0.0, a.time, 400))
    cfg.dt = min(cfg.dt, cfg.h0_over_radius * cfg.thread_radius / (2.0 * max(C_max, 1e-6)))
    tag = f"{a.program}_{a.bed_molten}" + (f"_g{a.bed_g0:g}" if a.bed_g0 is not None else "")
    out = Path(a.out) if a.out else ROOT / "runs" / "klipper_line" / f"{tag}.h5"
    sim = VTPSimulation(cfg, nozzle, out=out)
    p0 = nozzle.position(0.0) * 1e3
    print(f"{a.program}: extrusion starts at t = {t0:.3f} s of the print, nozzle at {np.round(p0, 3)} mm; "
          f"peak exit speed {C_max * 1e3:.1f} mm/s -> time step {cfg.dt * 1e3:.3f} ms", flush=True)
    summary = sim.run(a.time)
    sim.save()
    print(f"viewer: {sim.export_viewer()}")
    print(json.dumps(dict(tag=tag, t0=t0, summary=summary), indent=1, default=float))


if __name__ == "__main__":
    main()
