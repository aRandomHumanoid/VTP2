"""M4 case: one VTP line. A nozzle moves at V = V* C along x, H = H* D_t above the bed, extruding TPU.

Usage:
    python cases/m4_single_line.py --vstar 0.3 --hstar 3 --time 0.5
    python cases/m4_single_line.py --vstar 0.3 --hstar 3 --time 0.5 --stationary   # stationary-nozzle coiling

Uses the placeholder material card unless --material is given: results are not validation-grade
until the card holds measured values (M2).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import vtp2  # noqa: F401
from vtp2.contact.stiffness import initial_kappa
from vtp2.metrics import pattern_descriptors
from vtp2.nozzle import AnalyticNozzle
from vtp2.simulation import VTPConfig, VTPSimulation

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vstar", type=float, default=0.3)
    ap.add_argument("--hstar", type=float, default=3.0)
    ap.add_argument("--speed", type=float, default=0.03, help="exit speed C, m/s")
    ap.add_argument("--time", type=float, default=0.5)
    ap.add_argument("--stationary", action="store_true")
    ap.add_argument("--material", type=str, default=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--bed-adhesion", action=argparse.BooleanOptionalAction, default=True,
                    help="hot thread anchors to the bed where it lands (--no-bed-adhesion: friction only, a non-stick bed)")
    ap.add_argument("--bed-roughness", type=float, default=3e-7,
                    help="m, roughness the melt fills to wet the bed: 3e-7 smooth PEI or glass, 2e-5 textured PEI")
    ap.add_argument("--bed-grow-width", action="store_true", help="grow each anchor's contact width by Hopper spreading")
    ap.add_argument("--bed-molten", choices=["mode", "peel", "hold"], default="mode",
                    help="how a molten contact gives way: peel or draw by the stress rule (mode), always peel, or hold")
    ap.add_argument("--bed-g0", type=float, default=None, help="fresh-contact adhesion energy G0, J/m^2 (default: card)")
    ap.add_argument("--nozzle-temp", type=float, default=210.0, help="nozzle (melt) temperature, C")
    ap.add_argument("--pile-stop-diameters", type=float, default=1.0,
                    help="stop when thread laid earlier lies under the nozzle face within this many thread diameters "
                         "of the exit; 0 disables")
    a = ap.parse_args()
    cfg = VTPConfig(material=a.material, seed=a.seed, bed_adhesion=a.bed_adhesion, bed_roughness=a.bed_roughness,
                    bed_grow_width=a.bed_grow_width, bed_molten=a.bed_molten, bed_g0=a.bed_g0,
                    pile_stop_diameters=a.pile_stop_diameters if a.pile_stop_diameters > 0 else None,
                    T_nozzle=a.nozzle_temp + 273.15)
    D = 2 * cfg.thread_radius
    H = a.hstar * D
    V = 0.0 if a.stationary else a.vstar * a.speed
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, H), velocity=(V, 0.0, 0.0), axis=(0, 0, -1), speed=a.speed)
    tag = f"{'stat' if a.stationary else f'vstar{a.vstar:.2f}'}_hstar{a.hstar:.1f}_seed{a.seed}"
    out = Path(a.out) if a.out else ROOT / "runs" / "m4" / f"{tag}.h5"
    sim = VTPSimulation(cfg, nozzle, out=out)
    rng = np.random.default_rng(a.seed)
    sim.rod.x[:-2, :2] += 1e-3 * cfg.thread_radius * rng.standard_normal((sim.rod.n - 2, 2))
    summary = sim.run(a.time)
    sim.save()
    sim.export_vtk()
    print(f"viewer: {sim.export_viewer()}")
    desc = pattern_descriptors(sim.rod.x, sim.birth, cfg.thread_radius, nozzle_velocity=(V, 0, 0))
    print(json.dumps(dict(tag=tag, summary=summary, pattern=desc), indent=1, default=float))


if __name__ == "__main__":
    main()
