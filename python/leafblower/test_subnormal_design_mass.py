"""GH1-F6 (leafblower-xlef): tiny and subnormal design weights carry the solved cell masses,
and harvest() warns with the core's text when weights are not finite. The R twin is
tests/testthat/test-subnormal-design-mass.R."""

import os
import re

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import pytest

import leafblower._harvest as H
from leafblower import harvest

pytestmark = pytest.mark.filterwarnings("ignore::UserWarning")

TRUE_MIN = np.nextafter(0.0, 1.0)
A = np.repeat(["x", "y"], 200)
DF = pd.DataFrame({"a": A, "b": np.tile(["p", "q"], 200)})
HALF = {"a": {"x": .5, "y": .5}, "b": {"p": .5, "q": .5}}


def _run(df, tgt, d, method, **kw):
    out = harvest(df, tgt, design_weights=np.asarray(d, float), method=method,
                  attach_weights=False, **kw)
    return out["weights"], out["result"]


def _tiny(y):
    return np.repeat([1.0, y], 200)


@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
def test_oris_subnormal_cell_with_floor(bounds_mode):
    w, _ = _run(DF, HALF, _tiny(1e-320), "oris", min_weight=.1, max_weight=5, bounds_mode=bounds_mode)
    assert np.all(np.isfinite(w)) and np.all(w[A == "y"] > 0)


def test_raking_cell_below_old_guard():
    w, res = _run(DF, HALF, _tiny(1e-13), "raking", min_weight=0, max_weight=5)
    assert res["status"] == 0
    assert np.max(np.abs(w - 1)) <= 1e-8


def test_greenkhorn_reports_returned_residual():
    _, res = _run(DF, HALF, _tiny(1e-320), "greenkhorn", min_weight=.1, max_weight=5)
    assert res["max_error"] <= 1e-12


def test_newton_keeps_smallest_row():
    d = np.r_[np.full(9, 1.1), TRUE_MIN, 1.1]
    df = pd.DataFrame({"a": ["x"] * 10 + ["y"]})
    w, _ = _run(df, {"a": {"x": .5, "y": .5}}, d, "newton_kl", min_weight=0, max_weight=100)
    assert w[9] == TRUE_MIN


def test_newton_lifts_a_subnormal_non_na_total():
    df = pd.DataFrame({"a": pd.Categorical(["p", "q", None, None], categories=["p", "q"])})
    _, res = _run(df, {"a": {"p": .5, "q": .5}}, [1e-310, 1e-310, 2, 2], "newton_kl")
    assert res["status"] == 0
    assert res["max_error"] < 1e-6


def _r28(**kw):
    lv = [f"c{i:02d}" for i in range(64)]
    t = [2.0 ** -1028] + [2.0 ** -20] * 62
    t.append(1 - sum(t))
    return _run(pd.DataFrame({"a": pd.Categorical(lv, categories=lv)}), {"a": dict(zip(lv, t))},
                np.ones(64), "oris", min_weight=0, max_weight=1.5, **kw)


def test_oris_category_of_a_subnormal_target_keeps_its_mass():
    w, _ = _r28()
    assert np.all(w > 0)


def test_oris_keeps_a_mass_below_exp_minus_700():
    # GH1-F72. No cap binds on the first two cells, so their weights keep the ratio of their targets.
    w, _ = _r28(convergence={"metric": "max_err"})
    assert abs(w[0] / 2.0 ** -1008 / w[1] - 1) <= 1e-11
    assert w[0] == pytest.approx(3.674961e-304, rel=1e-6, abs=0)


def test_warning_names_non_finite_weights(monkeypatch):
    real = H.calibrate
    text = ("non-finite weights: 0 of 400 returned weights and 3 of 400 best_weights are NaN or Inf; "
            "they are not valid calibration weights")

    def fake(*a, **k):
        rc, w, res = real(*a, **k)
        res["status"], res["message"] = 1, text
        return rc, w, res

    monkeypatch.setattr(H, "calibrate", fake)
    with pytest.warns(UserWarning, match=re.escape("leafblower: " + text)):
        harvest(DF, HALF, method="raking")


def test_newton_kl_prints_nothing_at_verbose_0(capfd):
    # GH1-F65 (leafblower-5gyp.67): a degenerate run printed one line per step at verbose 0
    harvest(pd.DataFrame({"a": ["a", "b", "b", "b"]}), {"a": {"a": .5, "b": .5}}, method="newton_kl",
            design_weights=np.array([1e-20, 1.0, 1.0, 1.0]), min_weight=0, max_weight=5)
    assert capfd.readouterr() == ("", "")


NA_CASES = {
    "sinkhorn": ("1000100", ".222110", "1010001", np.array([1, 2, 2, .01, 2, 1]) * 7 / 8.01,
                 [{"0": 0, "1": 1}, {"0": 0, "1": 1, "2": 0}, {"0": .8199, "1": .1801}], 7),
    "raking": (".210012", "1010010", "2002011", [1.1667, 2.3333, .5833, 1.1667, 1.1667, .5833],
               [{"0": .2593, "1": .3059, "2": .4348}, {"0": .6724, "1": .3276}, {"0": .6732, "1": .2591, "2": .0677}], 5),
}


@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
@pytest.mark.parametrize("method", NA_CASES)
def test_mass_that_rounds_to_zero_in_a_step_grows_again(method, bounds_mode):
    a, b, c, d, tgt, cap = NA_CASES[method]
    df = pd.DataFrame({k: [None if x == "." else x for x in v] for k, v in zip("abc", (a, b, c))})
    w, r = _run(df, dict(zip("abc", tgt)), [TRUE_MIN, *d], method, max_weight=cap, max_iterations=300,
                bounds_mode=bounds_mode)
    assert r["status"] == 0
    assert w[0] > .1


@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn", "chebyshev", "greg", "logit", "newton_kl"])
def test_marginal_kl_of_a_margin_of_a_few_smallest_doubles(method):
    data = pd.DataFrame({"a": ["0", "1", None], "b": ["0", "0", "1"]})
    targets = {"a": {"0": .4, "1": .6}, "b": {"0": 0., "1": 1.}}
    r = harvest(data, targets, method=method, max_weight=3, design_weights=np.array([5e-324, 5e-324, 3.]),
                convergence={"metric": "marginal_kl", "absolute": 1e-8}, attach_weights=False)
    w = np.asarray(r["weights"])
    share = w[:2] / w[:2].sum()
    t = np.array([.4, .6])
    assert r["result"]["margin_kl"] == pytest.approx(np.sum(t * np.log(t / share)), abs=1e-6)
