"""Legacy-VTK export of a thread (polyline) with per-vertex fields, for ParaView.

write_polyline writes one frame; write_series writes every frame of a run plus a ``.vtk.series`` file, which
ParaView (5.5 and later) opens as one time-varying dataset.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np


def write_polyline(path, x, fields=None, binary=False):
    """Write vertices x (n, 3) as one polyline; fields: {name: (n,) array} written as point data."""
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    fields = fields or {}
    for name, values in fields.items():
        if np.asarray(values).size != n:
            raise ValueError(f"field {name} has {np.asarray(values).size} values for {n} vertices")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if binary:  # legacy binary VTK is big-endian
        out = [b"# vtk DataFile Version 3.0\nVTP2 thread\nBINARY\nDATASET POLYDATA\n",
               f"POINTS {n} float\n".encode(), x.astype(">f4").tobytes(), b"\n",
               f"LINES 1 {n + 1}\n".encode(), np.concatenate([[n], np.arange(n)]).astype(">i4").tobytes(), b"\n"]
        if fields:
            out.append(f"POINT_DATA {n}\n".encode())
            for name, values in fields.items():
                out += [f"SCALARS {name} float 1\nLOOKUP_TABLE default\n".encode(),
                        np.asarray(values, dtype=float).ravel().astype(">f4").tobytes(), b"\n"]
        path.write_bytes(b"".join(out))
        return path
    lines = ["# vtk DataFile Version 3.0", "VTP2 thread", "ASCII", "DATASET POLYDATA", f"POINTS {n} double"]
    lines += [f"{p[0]:.9e} {p[1]:.9e} {p[2]:.9e}" for p in x]
    lines.append(f"LINES 1 {n + 1}")
    lines.append(" ".join([str(n)] + [str(i) for i in range(n)]))
    if fields:
        lines.append(f"POINT_DATA {n}")
        for name, values in fields.items():
            v = np.asarray(values, dtype=float).ravel()
            lines.append(f"SCALARS {name} double 1")
            lines.append("LOOKUP_TABLE default")
            lines += [f"{a:.9e}" for a in v]
    path.write_text("\n".join(lines) + "\n")
    return path


def _vtk_name(name, unit):
    tag = {"°C": "C", "mm/s": "mm_s", "": ""}.get(unit, unit)
    return re.sub(r"[^A-Za-z0-9_]", "_", f"{name}_{tag}" if tag else name)


def write_series(run, out_dir, stem=None, binary=True):
    """Every frame of a viewer Run (vtp2.viewer.load_run) as <stem>_<k>.vtk, plus <stem>.vtk.series.

    Positions stay in metres; fields carry their unit in the name (T_C, radius_mm, birth_s, ...)."""
    from .viewer import FIELDS
    out_dir = Path(out_dir)
    stem = stem or run.name
    files = []
    for k, (t, x) in enumerate(zip(run.times, run.x)):
        fields = {_vtk_name(name, FIELDS.get(name, (name, ""))[1]): frames[k] for name, frames in run.fields.items()}
        name = f"{stem}_{k:06d}.vtk"
        write_polyline(out_dir / name, x, fields, binary=binary)
        files.append({"name": name, "time": float(t)})
    series = out_dir / f"{stem}.vtk.series"
    series.write_text(json.dumps({"file-series-version": "1.0", "files": files}, indent=1))
    return series
