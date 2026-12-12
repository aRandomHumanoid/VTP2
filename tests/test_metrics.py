"""M5 verification: tangling and arch metrics on configurations with known answers."""
import math

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2 import metrics as mt


def ring(center, normal_axis, R=1.0, n=200):
    t = np.linspace(0, 2 * math.pi, n)
    c, s = R * np.cos(t), R * np.sin(t)
    if normal_axis == "z":
        pts = np.stack([c, s, 0 * t], axis=1)
    else:  # ring in the xz plane
        pts = np.stack([c, 0 * t, s], axis=1)
    return pts + np.asarray(center)


def test_gauss_linking_of_linked_rings_is_one():
    a = ring((0, 0, 0), "z")
    b = ring((1, 0, 0), "y")  # passes through the first ring once
    assert abs(mt.gauss_linking(a, b)) == pytest.approx(1.0, abs=1e-6)


def test_gauss_linking_of_separate_rings_is_zero():
    a = ring((0, 0, 0), "z")
    b = ring((5, 0, 0), "y")
    assert abs(mt.gauss_linking(a, b)) == pytest.approx(0.0, abs=1e-6)


def two_strands(later_below):
    # first strand along x at z = 1 (born first), second along y crossing it, born later
    s = np.linspace(-1, 1, 21)
    a = np.stack([s, 0 * s, np.full_like(s, 1.0)], axis=1)
    b = np.stack([0 * s + 0.05, s, np.full_like(s, 0.5 if later_below else 1.5)], axis=1)
    x = np.concatenate([a, b])
    birth = np.concatenate([np.linspace(0, 1, 21), np.linspace(2, 3, 21)])
    return x, birth


@pytest.mark.parametrize("below", [True, False])
def test_inverted_crossing_detects_later_strand_below(below):
    x, birth = two_strands(below)
    cr = [c for c in mt.crossings(x, birth) if abs(c["j"] - c["i"]) > 2]
    assert len(cr) == 1
    assert cr[0]["inverted"] is below


def test_arch_between_two_supports():
    r = 0.25
    s = np.linspace(0, 10, 101)
    z = np.where((s > 3) & (s < 7), r + 2.0 - 0.1 * np.sin(np.pi * (s - 3) / 4), r)
    x = np.stack([s, 0 * s, z], axis=1)
    arches = mt.arch_catalog(x, np.linspace(0, 1, 101), r)
    assert len(arches) == 1
    assert arches[0]["span"] == pytest.approx(4.2, abs=0.25)


def test_pattern_frequency_from_deposition_times():
    """A synthetic translating coil laid at known frequency is recovered from positions and birth times."""
    r, R, f, V = 0.25, 0.8, 7.0, 6.0
    t = np.linspace(0, 2, 4000)
    x = np.stack([V * t + R * np.cos(2 * math.pi * f * t), R * np.sin(2 * math.pi * f * t), np.full_like(t, r)], 1)
    d = mt.pattern_descriptors(x, t, r, nozzle_velocity=(V, 0, 0))
    assert d["frequency_hz"] == pytest.approx(f, rel=1e-3)
    assert d["coil_radius"] == pytest.approx(R, rel=0.02)
    assert d["regime"] == "coiling"


def test_vtk_polyline_export(tmp_path):
    from vtp2.vtk import write_polyline
    x = np.random.default_rng(0).standard_normal((5, 3))
    write_polyline(tmp_path / "t.vtk", x, {"T": np.arange(5.0)})
    text = (tmp_path / "t.vtk").read_text().splitlines()
    assert text[4] == "POINTS 5 double" and "LINES 1 6" in text and "SCALARS T double 1" in text
