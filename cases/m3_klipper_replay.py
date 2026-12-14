"""M3 end to end: a genuine Klipper batch-mode dump drives the coupled VTP simulation.

G-code -> Klipper batch mode (cases/klipper_sample, Klipper 9ef7a5b) -> step reader -> CoreXY nozzle path
and filament feed (pressure advance included) -> extruder model -> exit speed -> VTP simulation of the
wiggle line. The sample printer.cfg and test G-code stand in for the lab printer's own files.

Usage:
    python cases/m3_klipper_replay.py --time 0.5
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import vtp2  # noqa: F401
from vtp2.extruder import ExtruderModel
from vtp2.klipper import KlipperNozzle, align_to_final_position, clock_frequency, read_dump, read_printer_cfg
from vtp2.metrics import pattern_descriptors
from vtp2.simulation import VTPConfig, VTPSimulation

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = ROOT / "cases" / "klipper_sample"


class SINozzle:
    """Wraps a nozzle whose positions are in mm and exit speed in mm/s; reports SI units."""

    def __init__(self, nz, t0, bed_z_mm=0.0):
        self.nz, self.t0, self.bed = nz, t0, bed_z_mm

    def position(self, t):
        p = self.nz.position(self.t0 + t)
        p[2] -= self.bed
        return 1e-3 * p

    def nozzle_velocity(self, t):
        return 1e-3 * self.nz.nozzle_velocity(self.t0 + t)

    def direction(self, t):
        return self.nz.direction(self.t0 + t)

    def exit_speed(self, t):
        return 1e-3 * self.nz.exit_speed(self.t0 + t)

    def __repr__(self):
        return f"KlipperReplay({SAMPLE.name}, t0={self.t0:.4f} s)"


def build_nozzle(swell_radius_mm=0.25):
    lines = (SAMPLE / "test.txt").read_text().splitlines()
    steppers = read_dump(lines)
    kin, axes = read_printer_cfg(SAMPLE / "printer.cfg")
    f = clock_frequency(SAMPLE / "klipper.dict")
    paths = align_to_final_position(steppers, kin, axes, f, final_xyz=(100.0, 60.0, 1.0))
    # extruder model on a fine time grid from the replayed filament position (pressure advance included)
    t = np.linspace(0.0, 26.0, 26001)
    e = paths["e"](t)
    ex = ExtruderModel()
    Q = ex.simulate(t, e)  # mm^3/s out of the nozzle
    flow = lambda tq: float(np.interp(tq, t, Q))
    nz = KlipperNozzle(paths, flow, swell_radius_mm)
    # wiggle start: the first time the nozzle reaches X50 Y50
    x, y = paths["x"](t), paths["y"](t)
    i0 = int(np.argmax((np.abs(x - 50.0) < 0.02) & (np.abs(y - 50.0) < 0.02)))
    return nz, float(t[i0]), ex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--time", type=float, default=0.5)
    ap.add_argument("--material", type=str, default=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"))
    ap.add_argument("--bed-temp", type=float, default=60.0,
                    help="bed set temperature, C (PEI-coated steel; the surface runs about 15%% of the way to room "
                         "temperature below it)")
    a = ap.parse_args()
    nz, t0, ex = build_nozzle()
    nozzle = SINozzle(nz, t0)
    cfg = VTPConfig(material=a.material, T_bed=a.bed_temp + 273.15)
    # two steps per inserted vertex at the fastest exit speed in the window
    C_max = max(nozzle.exit_speed(t) for t in np.linspace(0.0, a.time, 200))
    cfg.dt = min(cfg.dt, cfg.h0_over_radius * cfg.thread_radius / (2.0 * C_max))
    sim = VTPSimulation(cfg, nozzle, out=ROOT / "runs" / "m3" / "klipper_wiggle.h5")
    print(f"peak exit speed {C_max * 1e3:.1f} mm/s -> time step {cfg.dt * 1e3:.3f} ms")
    print(f"wiggle starts at t = {t0:.3f} s of the print; extruder time constant {ex.time_constant() * 1e3:.1f} ms; "
          f"exit speed there {nozzle.exit_speed(0.0) * 1e3:.1f} mm/s; nozzle {nozzle.position(0.0) * 1e3} mm")
    summary = sim.run(a.time)
    sim.save()
    sim.export_vtk()
    print(f"viewer: {sim.export_viewer()}")
    v = nozzle.nozzle_velocity(0.5 * a.time)
    print(json.dumps(dict(summary=summary, pattern=pattern_descriptors(sim.rod.x, sim.birth, cfg.thread_radius,
                                                                        nozzle_velocity=v)), indent=1, default=float))


if __name__ == "__main__":
    main()
