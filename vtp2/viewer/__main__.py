"""python -m vtp2.viewer RUN.h5 [RUN.h5 ...] [-o OUT.html] [--site DIR] [--vtk DIR] [--max-frames N] [--open]"""
from __future__ import annotations

import argparse
import glob
import webbrowser
from pathlib import Path

from . import load_run, write_html, write_site


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m vtp2.viewer", description="Interactive viewer page for saved VTP2 runs.")
    ap.add_argument("runs", nargs="+", help="run files (.h5); globs are expanded")
    ap.add_argument("-o", "--out", help="output page (default: next to the run, or viewer.html beside several runs)")
    ap.add_argument("--site", help="write DIR/index.html plus one .json per run (for a web server) instead of one page")
    ap.add_argument("--vtk", help="also write a ParaView time series (legacy VTK + .vtk.series) per run into DIR")
    ap.add_argument("--max-frames", type=int, default=600, help="thin long histories to this many frames (default 600)")
    ap.add_argument("--open", action="store_true", help="open the page in the default browser")
    a = ap.parse_args(argv)
    paths = []
    for pattern in a.runs:
        hits = sorted(glob.glob(pattern))
        paths += [Path(h) for h in hits] if hits else [Path(pattern)]
    runs = [load_run(p) for p in paths]
    for p, r in zip(paths, runs):
        n = [len(x) for x in r.x]
        print(f"{p}: {len(r.times)} frames, {min(n)}-{max(n)} vertices, fields: {', '.join(r.fields)}")
    if a.site:
        out = write_site(runs, a.site, a.max_frames)
    else:
        out = Path(a.out) if a.out else (paths[0].with_suffix(".html") if len(paths) == 1 else paths[0].parent / "viewer.html")
        out = write_html(runs, out, a.max_frames)
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB)")
    if a.vtk:
        from ..vtk import write_series
        for r in runs:
            series = write_series(r, a.vtk)
            print(f"wrote {series}")
    if a.open:
        webbrowser.open(out.resolve().as_uri())


if __name__ == "__main__":
    main()
