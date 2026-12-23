"""GH1-F17 (leafblower-45ju): mirror of tests/testthat/test-zero-target.R. sinkhorn empties
a category with target 0, and its capacity step is the exact KL box projection."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["oris", "raking", "greenkhorn", "sinkhorn", "chebyshev", "greg",
           "logit", "newton_kl"]
pytestmark = pytest.mark.parametrize("mode", ["cell", "unit"])


def _run(cols, tg, mode, method="sinkhorn", levels=None, **kw):
    df = pd.DataFrame({k: pd.Categorical(v, categories=levels) for k, v in cols.items()})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=method, bounds_mode=mode, attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=np.float64), out["result"]["status"]


@pytest.mark.parametrize("method", METHODS)
def test_zero_target_category_goes_to_zero(method, mode):
    a = ["x"] * 150 + ["y"] * 90 + ["z"] * 60
    w, status = _run({"a": a, "b": ["s", "t"] * 150},
                     {"a": {"x": .6, "y": .4, "z": 0.}, "b": {"s": .5, "t": .5}}, mode, method)
    assert status == 0
    assert w[240:].sum() / 300 <= 1e-6


def test_best_capped_weights_when_the_zero_target_cannot_be_met(mode):
    w, status = _run({"a": ["x", "z"]}, {"a": {"x": 1., "z": 0.}}, mode,
                     min_weight=.2, max_weight=np.inf)
    np.testing.assert_allclose(w, [1.8, .2], rtol=1e-12)
    assert status == 5
    w, status = _run({"a": ["x", "z", "z"], "b": ["s", "t", "t"]},
                     {"a": {"x": 1., "z": 0.}, "b": {"s": .5, "t": .5}}, mode, max_weight=2.)
    np.testing.assert_allclose(w, [2., .5, .5], rtol=1e-12)
    assert status == 5


@pytest.mark.parametrize("method", METHODS)
def test_zero_target_level_without_rows_is_valid(method, mode):
    w, status = _run({"a": ["x", "y"]}, {"a": {"x": .5, "y": .5, "z": 0.}}, mode, method,
                     levels=["x", "y", "z"])
    np.testing.assert_allclose(w, [1., 1.], rtol=1e-12)
    assert status == 0


def test_capacity_that_ends_within_rounding_of_n(mode):
    w, status = _run({"b": ["p", "q", "r", "r"], "a": ["x", "x", "x", "z"]},
                     {"b": {"p": 1 / 3, "q": 1 / 3, "r": 1 / 3}, "a": {"x": 1., "z": 0.}}, mode,
                     design_weights=np.array([6., 1., 1., 1.]), max_weight=4 / 3)
    assert status == 0
    assert w.tolist() == [4 / 3, 4 / 3, 4 / 3, 2.0**-52]
    m = 2 - 5e-13
    w, status = _run({"a": ["x", "z"]}, {"a": {"x": 1., "z": 0.}}, mode, max_weight=m)
    assert status == 0
    assert w.tolist() == [m, 2 - m]


def test_total_stays_n_when_every_sweep_loses_mass(mode):
    w, _ = _run({"a": ["x", "z"], "b": ["t", "s"]},
                {"a": {"x": 1., "z": 0.}, "b": {"s": .5, "t": .5}}, mode,
                convergence={"metric": "max_err", "absolute": 1e-9})
    np.testing.assert_allclose(w.sum(), 2., rtol=1e-12)
