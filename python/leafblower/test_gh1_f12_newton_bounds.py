"""GH1-F12 (leafblower-a4fc): newton_kl solves inside the bounds and ends in the shared exit.
Mirror of tests/testthat/test-gh1-f12-newton-bounds.R."""
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest


def _run(d, tg, lo=0.0, hi=5.0, dw=None, conv=None, mode="unit", it=500):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(pd.DataFrame(d), tg, method="newton_kl", min_weight=lo, max_weight=hi,
                      design_weights=None if dw is None else np.asarray(dw, dtype=float),
                      convergence=conv, bounds_mode=mode, max_iterations=it, attach_weights=False)
    return np.asarray(out["weights"]), out["result"]


def _abs(tol):
    return {"metric": "max_err", "absolute": tol}


def test_t1_unit_mode_keeps_the_cap():
    t = 2.941176 / 20
    w, r = _run({"g": ["x"] + ["y"] * 19}, {"g": {"x": t, "y": 1 - t}}, hi=2.0)
    assert w.max() <= 2
    assert abs(w.sum() - 20) < 1e-12
    assert r["status"] == 5


@pytest.mark.parametrize("hi", [5.0, float("inf")])
def test_t4_min_weight_is_a_bound_of_the_solve(hi):
    w, r = _run({"a": ["x", "z"]}, {"a": {"x": 1.0, "z": 0.0}}, lo=.2, hi=hi, mode="cell")
    np.testing.assert_allclose(w, [1.8, .2], rtol=1e-6)
    assert r["status"] == 5


def test_t5_zero_design_rows_end_at_min_weight():
    w, r = _run({"a": list("xxyy")}, {"a": {"x": .5, "y": .5}}, lo=.2, hi=3.0, dw=[1, 0, 1, 1])
    np.testing.assert_allclose(w, [1.8, .2, 1, 1], rtol=1e-6)
    assert r["status"] == 0


def test_t6_one_category_per_margin_obeys_the_cap():
    w, r = _run({"a": ["x"] * 4}, {"a": {"x": 1.0}}, hi=1.5, dw=[1, 2, 3, 4])
    np.testing.assert_allclose(w, [1.25 / 3, 2.5 / 3, 1.25, 1.5], rtol=1e-12)
    assert r["status"] == 0


@pytest.mark.parametrize("order", ["pqr", "qpr"])
@pytest.mark.parametrize("dp", [1e-6, 1e-7, 1e-12])
def test_t7_tiny_design_weight(dp, order):
    d = {"a": pd.Categorical(["p"] + ["q"] * 600 + ["r"] * 399, categories=list(order))}
    t = {"p": .001, "q": .6, "r": .399}
    w, r = _run(d, {"a": {c: t[c] for c in order}}, dw=[dp] + [1] * 999, conv=_abs(1e-9), mode="cell")
    assert r["status"] == 0
    assert w[0] == pytest.approx(1, abs=1e-5)


def test_underflowing_design_share_keeps_its_capacity():
    w, _ = _run({"a": list("xxyy")}, {"a": {"x": .625, "y": .375}}, hi=1.5, dw=[2.0 ** -1074, 3, 1, 0])
    np.testing.assert_allclose(w, [1, 1.5, 1.5, 0], rtol=1e-6)


def test_f46_rows_in_no_category_count_in_the_error():
    w, r = _run({"a": ["x", None]}, {"a": {"x": 1.0}}, mode="cell")
    assert abs(r["max_error"] - abs(w[0] / w.sum() - 1)) <= 1e-11
    assert r["status"] == 0


@pytest.mark.parametrize("tol", [1e-9, 1e-12])
@pytest.mark.parametrize("z", [0.0, 1e-15, 1e-12])
def test_f26_tiny_target(z, tol):
    d = {"a": ["x"] * 150 + ["y"] * 90 + ["z"] * 60, "b": ["s", "t"] * 150}
    _, r = _run(d, {"a": {"x": .6 - z, "y": .4, "z": z}, "b": {"s": .5, "t": .5}}, conv=_abs(tol), mode="cell")
    assert r["status"] == 0
    assert r["max_error"] < tol


def test_f36_decrease_below_one_ulp_of_the_dual():
    bad = []
    for s in range(50):
        rng = np.random.default_rng(s)
        d = pd.DataFrame({v: rng.choice(list("abcd"), 60) for v in "abc"})
        wt = np.exp(rng.normal(size=60))
        tg = {v: {c: x / wt.sum() for c, x in pd.Series(wt).groupby(d[v]).sum().items()} for v in d}
        _, r = _run(d, tg, hi=1e3, conv=_abs(1e-12), mode="cell")
        if r["status"] != 0:
            bad.append(s)
    assert bad == []
