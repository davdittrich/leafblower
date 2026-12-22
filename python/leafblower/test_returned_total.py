"""GH1-F20 (leafblower-5gyp.22): every solver returns weights whose total is n in both bounds
modes, or stops with status 2 (mirror of tests/testthat/test-returned-total.R)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import functools
import operator
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
           "greg", "oris"]
MODES = ["cell", "unit"]


def _run(df, tg, m, mode, max_weight=1.5, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=m, bounds_mode=mode, max_weight=max_weight,
                      attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=np.float64), out["result"]["status"]


def _assert_total_n(w, n):
    # n * gamma_{4n+17}; reduce sums left to right without the compensation of Python 3.12's sum().
    ku = (4 * n + 17) * 2.0**-53
    assert abs(functools.reduce(operator.add, w.tolist()) - n) <= n * (ku / (1 - ku))


def _a(rows):
    return pd.DataFrame({"a": pd.Categorical(list(rows), categories=["x", "z"])})


@pytest.mark.parametrize("m", METHODS)
def test_feasible_unit_table_with_unequal_design(m):
    df = pd.DataFrame({"A": ["a1", "a1", "a2", "a2"], "B": ["b1", "b2", "b1", "b2"]})
    tg = {"A": {"a1": .625, "a2": .375}, "B": {"b1": .625, "b2": .375}}
    w, _ = _run(df, tg, m, "unit", design_weights=np.array([2.5, .375, .375, .75]))
    _assert_total_n(w, 4)


@pytest.mark.parametrize("last", [None, "one"])
@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("m", METHODS)
def test_zero_target_cell_beside_full_cells(m, mode, last):
    df = pd.DataFrame({"m1": ["zero", "one", "one", last], "m2": ["one", "zero", "one", last]})
    tg = {"m1": {"zero": 0.0, "one": 1.0}, "m2": {"zero": 0.0, "one": 1.0}}
    try:
        w, status = _run(df, tg, m, mode)
    except RuntimeError:
        return
    _assert_total_n(w, 4)
    assert status != 0


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("m", ["oris", "raking", "sinkhorn", "greenkhorn"])
def test_zero_target_rows_share_the_rest(m, mode):
    w, status = _run(_a("xzz"), {"a": {"x": 1.0, "z": 0.0}}, m, mode, max_weight=2.0)
    np.testing.assert_allclose(w, [2, .5, .5], rtol=1e-12)
    assert status == (6 if m == "oris" else 5)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("m", ["oris", "raking"])
def test_zero_target_row_sits_at_min_weight(m, mode):
    w, status = _run(_a("xz"), {"a": {"x": 1.0, "z": 0.0}}, m, mode, max_weight=np.inf,
                     min_weight=.2)
    np.testing.assert_allclose(w, [1.8, .2], rtol=1e-12)
    assert status != 0


@pytest.mark.parametrize("m", ["raking", "oris", "greenkhorn", "chebyshev"])
def test_cap_below_the_target_share(m):
    w, _ = _run(_a("xzz"), {"a": {"x": .9, "z": .1}}, m, "unit", max_weight=2.0)
    _assert_total_n(w, 3)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("m", METHODS)
def test_capacity_just_below_n_stops_at_entry(m, mode):
    df = pd.DataFrame({"a": ["x", "y", "y"]})
    with pytest.raises(RuntimeError, match=r"sum\(U_c\)=2\.9999997 < n=3"):
        _run(df, {"a": {"x": 1 / 3, "y": 2 / 3}}, m, mode, max_weight=.9999999)


@pytest.mark.parametrize("m", ["raking", "oris", "greenkhorn", "sinkhorn", "greg"])
def test_infeasible_random_tables_keep_total_n_and_the_cap(m):
    for seed in range(10):
        rng = np.random.default_rng(seed)
        df = pd.DataFrame({v: pd.Categorical(rng.choice(list("abc"), 60)) for v in "AB"})
        tg = {}
        for v in "AB":
            z = rng.exponential(size=3) + .02
            tg[v] = dict(zip("abc", z / z.sum()))
        w, _ = _run(df, tg, m, "unit", max_weight=1.3, min_weight=0.0,
                    convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-10})
        _assert_total_n(w, 60)
        assert w.max() <= 1.3


@pytest.mark.parametrize("m", METHODS)
def test_one_row_per_cell_table_without_a_fit(m):
    j = np.arange(20)
    df = pd.DataFrame({"a": pd.Categorical((j % 5).astype(str)), "b": pd.Categorical((j // 5).astype(str))})
    tg = {"a": {"0": .6, "1": .1, "2": .1, "3": .1, "4": .1}, "b": {str(i): .25 for i in range(4)}}
    w, _ = _run(df, tg, m, "unit", max_weight=2.0, min_weight=0.0)
    _assert_total_n(w, 20)
    assert w.max() <= 2 * (1 + 1e-9)


def test_margin_with_one_category():
    w, _ = _run(pd.DataFrame({"g": ["x"] * 4}), {"g": {"x": 1.0}}, "newton_kl", "cell",
                design_weights=np.full(4, 2.0))
    _assert_total_n(w, 4)


@pytest.mark.parametrize("budget", [5, 50])
@pytest.mark.parametrize("metric", ["max_err", "chi2", "l1_weight"])
def test_a_sweep_too_small_to_scale_never_replaces_a_usable_fit(metric, budget, monkeypatch):
    # GH1-F72. omega = 4 diverges: the total falls below 1e-300 at sweep 5. Sweep 1 is usable.
    monkeypatch.setenv("LBW_ORIS_FORCE_PATH", "log")
    df = pd.DataFrame({"a": list("xxyy"), "b": list("pqpq")})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, {"a": {"x": .7, "y": .3}, "b": {"p": .4, "q": .6}}, method="oris",
                      max_weight=np.inf, min_weight=0, max_iterations=budget, attach_weights=False,
                      design_weights=np.arange(1.0, 5.0), sor={"omega": 4},
                      convergence={"metric": metric, "rule": "threshold", "tol": 1e-12})
    _assert_total_n(out["weights"], 4)
    assert out["result"]["status"] != 0
    if metric == "max_err":
        assert out["result"]["max_error"] <= .2971
