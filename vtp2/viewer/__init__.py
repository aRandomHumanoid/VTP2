"""Run viewer: turns a saved run (any of the HDF5 layouts the cases write) into an interactive web page.

    python -m vtp2.viewer runs/m0/belt_ratio_0.00.h5             # writes runs/m0/belt_ratio_0.00.html
    python -m vtp2.viewer runs/m0/belt_ratio_*.h5 -o sweep.html  # several runs on one page, with a run picker
    python -m vtp2.viewer RUN.h5 --vtk runs/vtk                  # also a ParaView time series (.vtk.series)
    python -m vtp2.viewer RUN.h5 --site out/                     # index.html + one .json per run, for a web server

The page draws the thread as shaded tubes (WebGL), plays the saved history, colours it by any per-vertex field
(temperature, solid fraction, deposition time, radius, speed, height, arc length) and reports the values at a
clicked vertex. Frame data is quantized to 16 bits over each quantity's range across the run, delta-coded from
frame to frame (laid thread barely moves, so most deltas are zero) and gzipped; the page inflates it with the
browser's DecompressionStream, so one HTML file holds a whole run and opens without a server.

Saved layouts understood:
  * VTPSimulation (M3, M4): ``history/<k>/{x, T, chi[, birth, radius, speed, weld_i, weld_j]}`` and ``final/``.
  * Frame stacks (M0, and M1 from now on): ``frames`` (F, n_max, 3) padded with NaN, ``times``, attrs ``params``.
  * Final shape only (M1 runs saved before frame stacks): ``final_x``.
"""
from __future__ import annotations

import base64
import gzip
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numpy as np

TEMPLATE = Path(__file__).with_name("template.html")

# per-vertex quantities the page knows how to label: name -> (label, unit); values are kept in these units
FIELDS = {
    "T": ("Temperature", "°C"),
    "chi": ("Solid fraction", ""),
    "birth": ("Deposition time", "s"),
    "radius": ("Radius", "mm"),
    "speed": ("Speed", "mm/s"),
    "z": ("Height above bed", "mm"),
    "arc": ("Arc length from free end", "mm"),
}
NAN16 = 65535  # quantized code reserved for "no value"


@dataclass
class Run:
    """A run normalized for display: positions in metres, fields in the display units of FIELDS."""
    name: str
    title: str
    times: np.ndarray                      # (F,) s
    x: list                                # F arrays (n_k, 3), m
    fields: dict = field(default_factory=dict)   # name -> F arrays (n_k,), NaN where unknown
    welds: list | None = None              # F arrays (m_k, 2) of vertex indices, or None
    radius: float = 1e-3                   # nominal thread radius (m), drawn where no radius field
    bed_z: float = 0.0                     # m
    belt_velocity: tuple = (0.0, 0.0)      # m/s, the bed grid moves with it
    subtitle: str = ""
    info: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)


# ------------------------------------------------------------------------------------------- loading

def load_run(path) -> Run:
    """Read any saved run layout into a Run, adding the derived fields (height, arc length)."""
    path = Path(path)
    with h5py.File(path, "r") as f:
        if "history" in f:
            run = _load_simulation(f)
        elif "frames" in f:
            run = _load_frames(f)
        elif "final_x" in f:
            run = _load_final_only(f)
        else:
            raise ValueError(f"{path}: not a VTP2 run file (no history, frames or final_x)")
    run.name = path.stem
    if not run.title:
        run.title = path.stem
    _add_derived(run)
    run.fields = {k: v for k, v in run.fields.items() if any(np.isfinite(a).any() for a in v)}
    return run


def _attr_json(f, key):
    return json.loads(f.attrs[key]) if key in f.attrs else {}


def _case_title(params):
    if "ratio" in params:
        return f"M0 belt coiling, belt/feed = {params['ratio']:.2f}"
    if "nozzle_radius" in params and "height" in params:
        # runs saved before the no-slip ties existed carry neither flag, and had no ties
        plate, threads = bool(params.get("stick_plate", False)), bool(params.get("stick_threads", False))
        ties = {(False, False): "no ties", (True, False): "plate ties", (False, True): "strand ties",
                (True, True): "strand and plate ties"}[(plate, threads)]
        return f"M1 viscous coiling, H = {1e3 * params['height']:.0f} mm, {ties}"
    return ""


def _load_frames(f):
    params = _attr_json(f, "params")
    stack = f["frames"][...]
    times = np.asarray(f["times"][...], dtype=float)
    x = []
    for fr in stack:
        n = int(np.count_nonzero(~np.isnan(fr[:, 0])))  # padding is at the end
        x.append(np.asarray(fr[:n], dtype=float))
    radius = float(params.get("radius", params.get("nozzle_radius", 1e-3)))
    if "ratio" in params:
        belt = (params["ratio"] * params.get("feed_speed", 0.0), 0.0)
    else:
        belt = (float(params.get("belt_speed", 0.0)), 0.0)
    # M0 never remeshes, so a vertex keeps its index for the whole run (insertion goes before the last vertex)
    stable = bool(f.attrs["index_stable"]) if "index_stable" in f.attrs else "ratio" in params
    run = Run(name="", title=_case_title(params), times=times, x=x, radius=radius, belt_velocity=belt)
    if stable:
        counts = np.array([len(a) for a in x])
        if counts[-1] > counts[0]:  # fed by insertion (early runs used a fixed-length guide instead)
            run.fields["birth"] = _births_from_growth(times, counts)
        run.fields["speed"] = _speeds_by_index(times, x)
    else:
        run.notes.append("Vertices are renumbered by remeshing in this run, so deposition time and speed are not "
                         "available; arc length from the free end shows deposition order.")
    run.info = {k: v for k, v in (("parameters", params), ("statistics", _attr_json(f, "stats")),
                                  ("pattern", _attr_json(f, "pattern")), ("result", _attr_json(f, "result"))) if v}
    return run


def _load_final_only(f):
    params = _attr_json(f, "params")
    result = _attr_json(f, "result")
    x = np.asarray(f["final_x"][...], dtype=float)
    t_end = float(params.get("sim_time", 0.0))
    radius = float(params.get("nozzle_radius", params.get("radius", 1e-3)))
    run = Run(name="", title=_case_title(params), times=np.array([t_end]), x=[x], radius=radius,
              belt_velocity=(float(params.get("belt_speed", 0.0)), 0.0))
    run.notes.append("This file holds only the final shape (saved before the case recorded a history); "
                     "re-run the case to get an animation.")
    run.info = {k: v for k, v in (("parameters", params), ("result", result)) if v}
    return run


def _vertex_radius(edge_radius, n):
    r = np.asarray(edge_radius, dtype=float)
    if r.size == n:
        return r
    out = np.empty(n)
    out[0], out[-1] = r[0], r[-1]
    out[1:-1] = 0.5 * (r[:-1] + r[1:])
    return out


def _load_simulation(f):
    man = _attr_json(f, "manifest")
    cfg = man.get("config", {})
    r0 = float(cfg.get("thread_radius", 2.5e-4))
    names = ("T", "chi", "birth", "radius", "speed")
    times, xs, welds = [], [], []
    fields = {k: [] for k in names}
    have_welds = False

    def take(g, n, t):
        times.append(t)
        xs.append(np.asarray(g["x"][...], dtype=float))
        fields["T"].append(np.asarray(g["T"][...], dtype=float) - 273.15)
        fields["chi"].append(np.asarray(g["chi"][...], dtype=float))
        fields["birth"].append(np.asarray(g["birth"][...], dtype=float) if "birth" in g else np.full(n, np.nan))
        fields["radius"].append(1e3 * _vertex_radius(g["radius"][...], n) if "radius" in g else np.full(n, np.nan))
        fields["speed"].append(1e3 * np.asarray(g["speed"][...], dtype=float) if "speed" in g else np.full(n, np.nan))
        if "weld_i" in g:
            welds.append(np.stack([g["weld_i"][...], g["weld_j"][...]], axis=1).astype(np.int64))
            return True
        welds.append(np.zeros((0, 2), dtype=np.int64))
        return False

    hist = f["history"]
    for key in sorted(hist.keys()):
        g = hist[key]
        have_welds |= take(g, g["x"].shape[0], float(g.attrs["t"]))
    notes = []
    if "final" in f:
        fin = f["final"]
        xf = fin["x"][...]
        same = xs and xs[-1].shape == xf.shape and np.allclose(xs[-1], xf, atol=1e-7)
        if not same:
            if "t" in fin.attrs:
                tf = float(fin.attrs["t"])
            else:
                step = times[-1] - times[-2] if len(times) > 1 else 0.01
                tf = (times[-1] + step) if times else 0.0
                notes.append("The final frame's time is estimated (this run was saved before final/t was recorded).")
            have_welds |= take(fin, xf.shape[0], tf)
    if not any(np.isfinite(a).any() for a in fields["birth"][:-1]) and len(times) > 1:
        notes.append("This run was saved before per-frame deposition times, radius and speed were recorded: "
                     "only the final frame has them.")
    mat = man.get("material", {})
    sub = " · ".join(s for s in (mat.get("name", ""), f"material card {mat['status']}" if mat.get("status") else "")
                     if s)
    run = Run(name="", title=_nozzle_title(man.get("nozzle", "")), times=np.array(times), x=xs, fields=fields,
              welds=welds if have_welds else None,
              radius=r0, subtitle=sub, notes=notes)
    run.info = {"configuration": cfg, "nozzle": man.get("nozzle", ""), "version": man.get("vtp2_version", "")}
    return run


def _nozzle_title(nozzle):
    """A readable title from the manifest's nozzle description ('' leaves the file name)."""
    if nozzle.startswith("KlipperReplay"):
        m = re.match(r"KlipperReplay\(([^,)]*)", nozzle)
        return f"Klipper replay: {m.group(1)}" if m else "Klipper replay"
    m = re.match(r"(AnalyticNozzle|PausingNozzle)\(position0=\(([^)]*)\), velocity=\(([^)]*)\)", nozzle)
    if m:
        p0 = [float(s) for s in m.group(2).split(",")]
        v = [float(s) for s in m.group(3).split(",")]
        speed = 1e3 * float(np.linalg.norm(v))
        where = f"H = {1e3 * p0[2]:.2f} mm"
        if m.group(1) == "PausingNozzle":
            T = re.search(r"period=([\d.eE+-]+)", nozzle); f = re.search(r"pause_fraction=([\d.eE+-]+)", nozzle)
            T, f = (float(T.group(1)) if T else 0.0), (float(f.group(1)) if f else 0.0)
            return f"Stop-and-go line, {speed:.0f} mm/s moving, paused {100 * f:.0f}% of each {1e3 * T:.0f} ms, {where}"
        return f"Single line, V = {speed:.0f} mm/s, {where}" if speed > 0 else f"Stationary nozzle, {where}"
    return ""


def _births_from_growth(times, counts):
    """Deposition times for a run whose vertices keep their indices.

    Insertion goes before the last (nozzle) vertex, so the vertex at index j appeared when the count reached
    j + 2; the time is interpolated between the frames that bracket that count."""
    counts_actual = np.asarray(counts)
    counts = np.maximum.accumulate(counts_actual)
    need = np.arange(counts.max()) + 2
    k = np.searchsorted(counts, need, side="left")
    birth = np.empty(need.size)
    for j, (kk, nj) in enumerate(zip(k, need)):
        if kk >= len(counts):
            birth[j] = times[-1]
        elif kk == 0:
            birth[j] = times[0] * min(1.0, nj / max(counts[0], 1))
        else:
            c0, c1 = counts[kk - 1], counts[kk]
            birth[j] = times[kk - 1] + (nj - c0) / max(c1 - c0, 1) * (times[kk] - times[kk - 1])
    out = []
    for t, n in zip(times, counts_actual):
        b = np.minimum(birth[:n].copy(), t)
        b[n - 1] = t  # the nozzle vertex is still leaving
        out.append(b)
    return out


def _speeds_by_index(times, xs):
    """Frame-averaged speed (mm/s) of each vertex, for runs whose vertices keep their indices."""
    out = []
    for k in range(len(xs)):
        a = 1 if k == 0 else k   # the first frame borrows the second frame's estimate
        if len(xs) < 2:
            out.append(np.full(len(xs[k]), np.nan))
            continue
        x0, x1 = xs[a - 1], xs[a]
        m = min(len(x0), len(x1)) - 1  # indices from the old nozzle vertex on were shifted by insertion
        dt = times[a] - times[a - 1]
        s = np.full(len(xs[k]), np.nan)
        if m > 0 and dt > 0:
            v = 1e3 * np.linalg.norm(x1[:m] - x0[:m], axis=1) / dt
            mm = min(m, len(s))
            s[:mm] = v[:mm]
            s[mm:] = v[mm - 1] if mm > 0 else np.nan
        out.append(s)
    return out


def _add_derived(run):
    run.fields["z"] = [1e3 * (a[:, 2] - run.bed_z) for a in run.x]
    arcs = []
    for a in run.x:
        e = np.linalg.norm(np.diff(a, axis=0), axis=1) if len(a) > 1 else np.zeros(0)
        arcs.append(1e3 * np.concatenate([[0.0], np.cumsum(e)]))
    run.fields["arc"] = arcs


# ------------------------------------------------------------------------------------------- encoding

def _slug(s):
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-") or "run"


def _clean(obj):
    """JSON-safe copy: NaN and infinities become null (JSON.parse rejects NaN)."""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (str, int, bool)) or obj is None:
        return obj
    return str(obj)


_ABS_PATH = re.compile(r"^(?:[A-Za-z]:[\\/]|\\\\|/)")


def _strip_paths(obj):
    """File names only: absolute paths in run metadata name the machine's folders, which a shared page shouldn't."""
    if isinstance(obj, dict):
        return {k: _strip_paths(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_strip_paths(v) for v in obj]
    if isinstance(obj, str) and _ABS_PATH.match(obj):
        return re.split(r"[\\/]", obj.rstrip("\\/"))[-1]
    return obj


def frame_subset(n_frames, max_frames):
    """Evenly spaced frame indices, always keeping the first and last."""
    if not max_frames or n_frames <= max_frames:
        return np.arange(n_frames)
    return np.unique(np.round(np.linspace(0, n_frames - 1, max_frames)).astype(int))


def _delta(chunks):
    """Frame-to-frame differences of uint16 arrays, modulo 2^16 (the page adds them back with wrap-around)."""
    prev = np.zeros(0, dtype=np.uint16)
    out = []
    for a in chunks:
        a = a.ravel()
        p = np.zeros_like(a)
        m = min(a.size, prev.size)
        p[:m] = prev[:m]
        out.append(a - p)  # uint16 arithmetic wraps
        prev = a
    return np.concatenate(out) if out else np.zeros(0, dtype=np.uint16)


def undelta(codes, sizes):
    """Inverse of _delta (used by the tests; the page does the same in JavaScript)."""
    out, prev, o = [], np.zeros(0, dtype=np.uint16), 0
    for s in sizes:
        d = codes[o:o + s]
        o += s
        p = np.zeros(s, dtype=np.uint16)
        m = min(s, prev.size)
        p[:m] = prev[:m]
        a = d + p
        out.append(a)
        prev = a
    return out


def encode_run(run: Run, max_frames=None, run_id=None):
    """The page's payload for one run: {"meta": {...}, "data": base64(gzip(sections))}."""
    idx = frame_subset(len(run.times), max_frames)
    xs = [1e3 * np.asarray(run.x[k], dtype=float) for k in idx]  # mm
    counts = [int(len(a)) for a in xs]
    allx = np.concatenate(xs)
    lo = allx.min(axis=0)
    span = np.maximum(allx.max(axis=0) - lo, 1e-9)
    blobs, sections, offset = [], {}, 0

    def add(name, arr):
        nonlocal offset
        b = arr.tobytes()
        pad = (-len(b)) % 4
        sections[name] = [offset, len(b)]
        blobs.append(b + b"\0" * pad)
        offset += len(b) + pad

    q = [np.round((a - lo) / span * 65535.0).astype("<u2") for a in xs]
    add("x", _delta(q).astype("<u2"))
    fields = []
    for name, frames in run.fields.items():
        vals = [np.asarray(frames[k], dtype=float) for k in idx]
        cat = np.concatenate(vals)
        fin = cat[np.isfinite(cat)]
        if fin.size == 0:
            continue
        flo, fhi = float(fin.min()), float(fin.max())
        if fhi - flo < 1e-12 * max(1.0, abs(flo)):
            fhi = flo + 1.0
        qf = []
        for v in vals:
            c = np.full(v.size, NAN16, dtype="<u2")
            ok = np.isfinite(v)
            c[ok] = np.round((v[ok] - flo) / (fhi - flo) * (NAN16 - 1)).astype("<u2")
            qf.append(c)
        add("f_" + name, _delta(qf).astype("<u2"))
        label, unit = FIELDS.get(name, (name, ""))
        fields.append(dict(name=name, label=label, unit=unit, lo=flo, hi=fhi, section="f_" + name))
    welds = None
    if run.welds is not None:
        wl = [np.asarray(run.welds[k], dtype="<i4").reshape(-1, 2) for k in idx]
        if any(len(w) for w in wl):
            add("welds", np.concatenate(wl).astype("<i4"))
            welds = dict(counts=[int(len(w)) for w in wl], section="welds")
    data = gzip.compress(b"".join(blobs), compresslevel=9, mtime=0)
    meta = dict(
        version=1, id=run_id or _slug(run.name), name=run.name, title=run.title, subtitle=run.subtitle,
        times=[float(f"{run.times[k]:.6g}") for k in idx], counts=counts,
        frames_total=int(len(run.times)), lo=lo.tolist(), span=span.tolist(),
        radius_mm=1e3 * run.radius, bed_z_mm=1e3 * run.bed_z,
        belt_mm_s=[1e3 * run.belt_velocity[0], 1e3 * run.belt_velocity[1]],
        fields=fields, welds=welds, sections=sections, raw_bytes=offset,
        info=_strip_paths(run.info), notes=run.notes)
    return dict(meta=_clean(meta), data=base64.b64encode(data).decode("ascii"))


def decode_payload(payload):
    """Python mirror of the page's decoder (for tests): positions in mm and fields, per frame."""
    meta = payload["meta"]
    raw = gzip.decompress(base64.b64decode(payload["data"]))
    counts = meta["counts"]

    def section(name, dtype):
        o, n = meta["sections"][name]
        return np.frombuffer(raw[o:o + n], dtype=dtype)

    q = undelta(section("x", "<u2"), [3 * c for c in counts])
    lo, span = np.array(meta["lo"]), np.array(meta["span"])
    xs = [lo + a.reshape(-1, 3) / 65535.0 * span for a in q]
    fields = {}
    for fd in meta["fields"]:
        codes = undelta(section(fd["section"], "<u2"), counts)
        vals = []
        for c in codes:
            v = fd["lo"] + c / (NAN16 - 1) * (fd["hi"] - fd["lo"])
            v[c == NAN16] = np.nan
            vals.append(v)
        fields[fd["name"]] = vals
    return xs, fields


# ------------------------------------------------------------------------------------------- pages

def _script_json(obj):
    return json.dumps(obj, separators=(",", ":"), ensure_ascii=True, allow_nan=False).replace("</", "<\\/")


def _unique_ids(runs):
    seen, ids = {}, []
    for r in runs:
        base = _slug(r.name)
        k = seen.get(base, 0)
        seen[base] = k + 1
        ids.append(base if k == 0 else f"{base}-{k + 1}")
    return ids


def write_html(runs, out, max_frames=600):
    """One self-contained page holding every run (a run picker appears when there is more than one)."""
    runs = list(runs)
    blocks = [f'<script type="application/json" class="vtp2-run">{_script_json(encode_run(r, max_frames, i))}'
              f"</script>" for r, i in zip(runs, _unique_ids(runs))]
    html = TEMPLATE.read_text(encoding="utf-8").replace("<!--VTP2-RUNS-->", "\n".join(blocks))
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    return out


def write_site(runs, out_dir, max_frames=600):
    """index.html plus one <id>.json per run, fetched on demand (needs a web server or an artifact host)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    runs = list(runs)
    index = []
    for r, i in zip(runs, _unique_ids(runs)):
        p = encode_run(r, max_frames, i)
        text = json.dumps(p, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
        (out_dir / f"{i}.json").write_text(text, encoding="utf-8")
        index.append(dict(id=i, title=r.title, file=f"{i}.json", bytes=len(text)))
    block = f'<script type="application/json" id="vtp2-index">{_script_json(index)}</script>'
    html = TEMPLATE.read_text(encoding="utf-8").replace("<!--VTP2-RUNS-->", block)
    (out_dir / "index.html").write_text(html, encoding="utf-8")
    return out_dir / "index.html"
