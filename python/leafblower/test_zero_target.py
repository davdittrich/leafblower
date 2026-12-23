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
from leafblower.test_helpers import METHODS, max_err

pytestmark = pytest.mark.parametrize("mode", ["cell", "unit"])


def _run(cols, tg, mode, method="sinkhorn", levels=None, **kw):
    df = pd.DataFrame({k: pd.Categorical(v, categories=levels) for k, v in cols.items()})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=method, bounds_mode=mode, attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=np.float64), out["result"]["status"]


_AB = {"a": ["x"] * 150 + ["y"] * 90 + ["z"] * 60, "b": ["s", "t"] * 150}
_AB_T = {"a": {"x": .6, "y": .4, "z": 0.}, "b": {"s": .5, "t": .5}}


@pytest.mark.parametrize("margins", ["a", "ab"])
@pytest.mark.parametrize("method", METHODS)
def test_zero_target_category_goes_to_zero(method, margins, mode):
    w, status = _run({v: _AB[v] for v in margins}, {v: _AB_T[v] for v in margins}, mode, method)
    assert status == 0
    assert w[240:].sum() / 300 <= 1e-6


@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn", "greg", "chebyshev"])
def test_zero_target_category_is_exactly_zero(method, mode):
    w, status = _run(_AB, _AB_T, mode, method, convergence={"metric": "max_err", "absolute": 1e-9})
    assert status == 0
    assert (w[240:] == 0).all()


@pytest.mark.parametrize("row,cap", [(0, 200.), (299, 5.)])
@pytest.mark.parametrize("method", METHODS)
def test_nearly_all_design_weight_on_one_row(method, row, cap, mode):
    # Row 0 has a positive target, row 299 a zero target.
    d = np.ones(300)
    d[row] = 1e12
    w, status = _run(_AB, _AB_T, mode, method, design_weights=d, max_weight=cap)
    assert status == 0
    assert max_err(w, pd.DataFrame(_AB), _AB_T) <= 1e-6  # both margins, from the weights
    np.testing.assert_allclose(w.sum(), 300., rtol=1e-12)


@pytest.mark.parametrize("tg,msg", [({"x": .5, "y": .25, "z": .25}, "level 'z' has the target 0.25, but no rows"),
                                    ({"x": .5, "y": .5 - 1e-13, "z": 1e-13}, "level 'z' has the target 1e-13, but no rows")])
def test_a_positive_target_without_rows_is_rejected(tg, msg, mode):
    with pytest.raises(RuntimeError, match=msg):
        _run({"a": ["x", "y"]}, {"a": tg}, mode, levels=["x", "y", "z"])


def test_best_capped_weights_when_the_zero_target_cannot_be_met(mode):
    w, status = _run({"a": ["x", "z"]}, {"a": {"x": 1., "z": 0.}}, mode,
                     min_weight=.2, max_weight=np.inf)
    np.testing.assert_allclose(w, [1.8, .2], rtol=1e-12)
    assert status == 5
    cols, tg = {"a": ["x", "z", "z"], "b": ["s", "t", "t"]}, {"a": {"x": 1., "z": 0.}, "b": {"s": .5, "t": .5}}
    for margins in ("a", "ab"):
        w, status = _run({v: cols[v] for v in margins}, {v: tg[v] for v in margins}, mode, max_weight=2.)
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
    w, status = _run({"a": ["x", "z"], "b": ["t", "s"]},
                {"a": {"x": 1., "z": 0.}, "b": {"s": .5, "t": .5}}, mode,
                convergence={"metric": "max_err", "absolute": 1e-9})
    np.testing.assert_allclose(w, [1., 1.], rtol=1e-12)
    assert status == 5
