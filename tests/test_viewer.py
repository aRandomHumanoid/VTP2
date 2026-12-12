"""Run viewer: the encoding round-trips, every saved layout loads, pages and ParaView series are well formed."""
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pytest

from vtp2.viewer import (NAN16, Run, _delta, decode_payload, encode_run, frame_subset, load_run, undelta,
                         write_html, write_site)
from vtp2.vtk import write_series

ROOT = Path(__file__).resolve().parents[1]


def synthetic_run(seed=0):
    """Counts that grow and shrink (remeshing), NaN gaps in a field, and welds."""
    rng = np.random.default_rng(seed)
    counts = [5, 9, 9, 7, 12]
    xs = [np.cumsum(rng.normal(scale=1e-3, size=(n, 3)), axis=0) for n in counts]
    T = [200.0 - 10 * rng.random(n) for n in counts]
    T[2][3] = np.nan
    welds = [np.zeros((0, 2), int), np.array([[0, 4]]), np.array([[1, 6], [2, 7]]), np.zeros((0, 2), int),
             np.array([[3, 10]])]
    return Run(name="synth", title="Synthetic", times=np.linspace(0.01, 0.05, 5), x=xs, fields={"T": T},
               welds=welds, radius=2.5e-4)


def test_delta_round_trip_wraps():
    a = [np.array([65535, 3, 0], np.uint16), np.array([0, 65535, 1, 7], np.uint16), np.array([5], np.uint16)]
    back = undelta(_delta(a), [x.size for x in a])
    for x, y in zip(a, back):
        np.testing.assert_array_equal(x, y)


def test_encode_decode_round_trip():
    run = synthetic_run()
    p = encode_run(run)
    json.dumps(p, allow_nan=False)  # the page parses it with JSON.parse
    xs, fields = decode_payload(p)
    span = np.array(p["meta"]["span"])
    for a, b in zip(run.x, xs):
        assert a.shape == b.shape
        assert np.all(np.abs(1e3 * a - b) <= span / 65535 * 0.51 + 1e-12)
    fd = next(f for f in p["meta"]["fields"] if f["name"] == "T")
    for a, b in zip(run.fields["T"], fields["T"]):
        np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
        ok = ~np.isnan(a)
        assert np.all(np.abs(a[ok] - b[ok]) <= (fd["hi"] - fd["lo"]) / (NAN16 - 1) * 0.51 + 1e-9)
    assert p["meta"]["welds"]["counts"] == [0, 1, 2, 0, 1]


def test_page_metadata_keeps_file_names_only():
    run = synthetic_run()
    run.info = {"configuration": {"material": r"C:\Users\someone\VTP2\materials\card.yaml", "dt": 1e-3,
                                  "out": "/home/someone/runs/a.h5", "note": "relative/path.yaml"}}
    cfg = encode_run(run)["meta"]["info"]["configuration"]
    assert cfg == {"material": "card.yaml", "dt": 1e-3, "out": "a.h5", "note": "relative/path.yaml"}


def test_frame_subset_keeps_ends():
    idx = frame_subset(1000, 7)
    assert idx[0] == 0 and idx[-1] == 999 and len(idx) == 7
    assert list(frame_subset(5, 10)) == [0, 1, 2, 3, 4]


def test_frame_stack_layout_derives_birth_and_speed(tmp_path):
    """M0 layout: insertion before the last vertex, so vertex j appears when the count reaches j + 2."""
    path = tmp_path / "belt.h5"
    counts = [4, 6, 8, 10]
    times = np.array([0.1, 0.2, 0.3, 0.4])
    stack = np.full((4, 10, 3), np.nan, np.float32)
    for k, n in enumerate(counts):
        stack[k, :n] = np.column_stack([np.arange(n) * 1e-3 + k * 1e-4, np.zeros(n), np.zeros(n)])
    with h5py.File(path, "w") as f:
        f["frames"] = stack
        f["times"] = times
        f.attrs["params"] = json.dumps(dict(radius=1.5e-3, ratio=0.5, feed_speed=0.04))
    run = load_run(path)
    assert [len(a) for a in run.x] == counts
    assert run.belt_velocity == (0.02, 0.0)
    b = run.fields["birth"][-1]
    # vertex 6 needs count 8, reached at frame 2 (t = 0.3); vertex 5 needs 7, halfway between 0.2 and 0.3
    assert b[6] == pytest.approx(0.3) and b[5] == pytest.approx(0.25)
    assert b[-1] == pytest.approx(0.4)  # the nozzle vertex
    np.testing.assert_allclose(run.fields["speed"][1][:3], 1.0, rtol=1e-4)  # 0.1 mm per 0.1 s = 1 mm/s
    assert "z" in run.fields and "arc" in run.fields


def test_final_only_layout(tmp_path):
    path = tmp_path / "m1.h5"
    with h5py.File(path, "w") as f:
        f["final_x"] = np.random.default_rng(0).random((20, 3))
        f.attrs["params"] = json.dumps(dict(nozzle_radius=1e-3, height=0.02, sim_time=4.0))
    run = load_run(path)
    assert len(run.x) == 1 and run.times[0] == 4.0
    assert run.title.startswith("M1") and run.notes


def test_simulation_layout_appends_final_frame(tmp_path):
    path = tmp_path / "sim.h5"
    with h5py.File(path, "w") as f:
        f.attrs["manifest"] = json.dumps(dict(config=dict(thread_radius=2.5e-4), material=dict(name="TPU", status="placeholder")))
        h = f.create_group("history")
        for k, n in enumerate([5, 8]):
            g = h.create_group(f"{k:06d}")
            g.attrs["t"] = 0.01 * (k + 1)
            g["x"] = np.random.default_rng(k).random((n, 3))
            g["T"] = np.full(n, 473.15)
            g["chi"] = np.zeros(n)
        fin = f.create_group("final")
        fin.attrs["t"] = 0.025
        fin["x"] = np.random.default_rng(9).random((9, 3))
        fin["T"] = np.full(9, 400.0)
        fin["chi"] = np.full(9, 0.5)
        fin["birth"] = np.linspace(0, 0.025, 9)
        fin["radius"] = np.full(8, 2.5e-4)  # per edge
        fin["weld_i"], fin["weld_j"] = np.array([0]), np.array([6])
    run = load_run(path)
    assert list(run.times) == [0.01, 0.02, 0.025]
    assert run.fields["T"][0][0] == pytest.approx(200.0)
    assert np.isnan(run.fields["birth"][0]).all() and np.isfinite(run.fields["birth"][-1]).all()
    np.testing.assert_allclose(run.fields["radius"][-1], 0.25)
    assert run.welds[-1].tolist() == [[0, 6]]
    assert "speed" not in run.fields  # never recorded in this file: dropped rather than shown as all-blank


def test_html_page_embeds_parseable_runs(tmp_path):
    out = write_html([synthetic_run(0), synthetic_run(1)], tmp_path / "v.html")
    html = out.read_text(encoding="utf-8")
    assert "<!--VTP2-RUNS-->" not in html and html.startswith("<!DOCTYPE html>")
    blocks = re.findall(r'<script type="application/json" class="vtp2-run">(.*?)</script>', html, re.S)
    assert len(blocks) == 2
    ids = [json.loads(b.replace("<\\/", "</"))["meta"]["id"] for b in blocks]
    assert ids == ["synth", "synth-2"]


def test_site_writes_index_and_json(tmp_path):
    index = write_site([synthetic_run()], tmp_path / "site")
    assert index.exists()
    p = json.loads((tmp_path / "site" / "synth.json").read_text())
    assert decode_payload(p)[0][0].shape == (5, 3)


def test_vtk_series(tmp_path):
    run = synthetic_run()
    series = write_series(run, tmp_path / "vtk")
    spec = json.loads(series.read_text())
    assert [f["time"] for f in spec["files"]] == pytest.approx(list(run.times))
    first = (tmp_path / "vtk" / spec["files"][0]["name"]).read_bytes()
    assert first.startswith(b"# vtk DataFile Version 3.0\nVTP2 thread\nBINARY\n")
    assert b"POINTS 5 float" in first and b"SCALARS T_C float 1" in first


@pytest.mark.slow
def test_simulation_run_saves_viewer_frames(tmp_path):
    """A short coupled run: every history frame carries birth, radius, speed and welds, and the page builds."""
    from vtp2.nozzle import AnalyticNozzle
    from vtp2.simulation import VTPConfig, VTPSimulation
    cfg = VTPConfig(material=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"), save_every=0.004)
    H = 3 * 2 * cfg.thread_radius
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, H), velocity=(0.01, 0.0, 0.0), axis=(0, 0, -1), speed=0.03)
    sim = VTPSimulation(cfg, nozzle, out=tmp_path / "line.h5", verbose=False)
    sim.run(0.016)
    sim.save()
    run = load_run(sim.out)
    assert len(run.times) == 4  # the final state is the last history frame, so it is not added twice
    for name in ("T", "chi", "birth", "radius", "speed"):
        assert np.isfinite(run.fields[name][0]).all(), name
    assert run.times[-1] == pytest.approx(sim.t)
    page = sim.export_viewer()
    assert page.exists() and page.stat().st_size > 10_000
