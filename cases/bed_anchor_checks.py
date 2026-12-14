"""Whole-rod checks of the bed anchors against closed-form adhesion mechanics (vtp2.bed_checks).

    .venv/Scripts/python cases/bed_anchor_checks.py            # writes runs/checks/bed_anchors.json
"""
from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import vtp2  # noqa: F401
from vtp2.bed_checks import run_all

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, default=6, help="bisection steps per check (each halves the bracket)")
    a = ap.parse_args()
    warnings.filterwarnings("ignore", message="Matrix is exactly singular")  # free twist of an unloaded end
    rows = run_all(iterations=a.iterations)
    out = ROOT / "runs" / "checks" / "bed_anchors.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
