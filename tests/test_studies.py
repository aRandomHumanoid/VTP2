"""M6 verification: Sobol indices and the GP surrogate on the Ishigami function (known analytically)."""
import json
import math

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2 import studies as sd

A_ISH, B_ISH = 7.0, 0.1
BOUNDS = [(-math.pi, math.pi)] * 3


def ishigami(X):
    return np.sin(X[:, 0]) + A_ISH * np.sin(X[:, 1]) ** 2 + B_ISH * X[:, 2] ** 4 * np.sin(X[:, 0])


def ishigami_exact():
    a, b = A_ISH, B_ISH
    V = a**2 / 8 + b * math.pi**4 / 5 + b**2 * math.pi**8 / 18 + 0.5
    V1 = 0.5 * (1 + b * math.pi**4 / 5) ** 2
    V2 = a**2 / 8
    V13 = b**2 * math.pi**8 * (1 / 18 - 1 / 50)
    return np.array([V1 / V, V2 / V, 0.0]), np.array([(V1 + V13) / V, V2 / V, V13 / V])


def test_direct_sobol_matches_ishigami():
    S1, ST = sd.sobol_indices(ishigami, 2**14, BOUNDS)
    e1, eT = ishigami_exact()
    assert np.allclose(S1, e1, atol=0.02)
    assert np.allclose(ST, eT, atol=0.02)


def test_gp_surrogate_sobol_from_a_few_hundred_runs():
    rng = np.random.default_rng(0)
    X = rng.uniform(-math.pi, math.pi, (300, 3))
    y = ishigami(X) + 0.05 * rng.standard_normal(300)  # a little run-to-run noise, as chaotic lay-downs give
    res = sd.surrogate_sobol(X, y, BOUNDS, n=4096)
    e1, eT = ishigami_exact()
    assert np.allclose(res["S1"], e1, atol=0.08)
    assert res["holdout_rmse"] < 0.25 * res["y_sd"]


def test_perturbed_ensemble_is_reproducible():
    a = sd.perturbed({"C": 30.0, "mu": 1e3}, {"C": 0.02}, 5, seed=3)
    b = sd.perturbed({"C": 30.0, "mu": 1e3}, {"C": 0.02}, 5, seed=3)
    assert a == b and all(p["mu"] == 1e3 for p in a) and len({p["seed"] for p in a}) == 5


def test_blind_prediction_record_hash(tmp_path):
    digest = sd.record_prediction(tmp_path / "pred.json", {"case": "wiggle"}, {"coil_radius_mm": [0.6, 0.8]})
    rec = json.loads((tmp_path / "pred.json").read_text())
    assert rec["sha256"] == digest and len(digest) == 64
