"""GH1-F32 (leafblower-5gyp.34): mirror of tests/testthat/test-gh1-f32.R. A cell whose
rows all have design weight 0 has zero reachable capacity in cell mode too (cell_box),
and preentry check 3b is strict."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_helpers import METHODS

MODES = ["cell", "unit"]


def _run(df, tg, m, mode, d, lo, hi):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df, tg, method=m, bounds_mode=mode, design_weights=d,
                       max_weight=hi, min_weight=lo, attach_weights=False)


def _z1(m, mode, lo, hi=1.2):
    df = pd.DataFrame({"a": pd.Categorical(["x", "x", "y", "y"]),
                       "b": pd.Categorical(["p", "q", "p", "q"])})
    tg = {"a": {"x": .5, "y": .5}, "b": {"p": .5, "q": .5}}
    return _run(df, tg, m, mode, np.array([1., 1., 1., 0.]), lo, hi)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("method", METHODS)
def test_z1_stops_at_entry_with_capacity_error(method, mode):
    with pytest.raises(RuntimeError, match=r"sum to n=4, but max_weight=.* allows a sum of at most 3\.6$"):
        _z1(method, mode, 0.0)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("method", METHODS)
def test_zero_support_cell_with_positive_floor_stops_at_check_3b(method, mode):
    with pytest.raises(RuntimeError, match=r"min_weight=0.2 is above 0, but rows with the design weight 0"):
        _z1(method, mode, 0.2)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("method", METHODS)
def test_check_3b_is_strict_at_1e_minus_12(method, mode):
    with pytest.raises(RuntimeError, match=r"min_weight=1e-12 is above 0, but rows with the design weight 0"):
        _z1(method, mode, 1e-12, hi=2.0)


@pytest.mark.parametrize("method", METHODS)
def test_zero_support_cell_with_capacity_elsewhere_stays_solvable(method):
    df = pd.DataFrame({"a": pd.Categorical(["x", "x", "y", "y", "z"]),
                       "b": pd.Categorical(["p", "q", "p", "q", "p"])})
    tg = {"a": {"x": .5, "y": .5, "z": 0.0}, "b": {"p": .6, "q": .4}}
    out = _run(df, tg, method, "cell", np.array([1., 1., 1., 1., 0.]), 0.0, 2.0)
    w = np.asarray(out["weights"], dtype=np.float64)
    assert out["result"]["status"] == 0
    assert abs(w.sum() - 5.0) <= 1e-6
    assert w[4] == 0.0
    assert w.max() <= 2.0 + 1e-9
