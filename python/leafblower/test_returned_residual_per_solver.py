"""GH #1 S2c: every solver reports max_error from the weights it returns, by its own
documented residual (mirror of tests/testthat/test-returned-residual-per-solver.R).

  logit:     count residual / n  (|target * n - achieved| / n)
  others:    proportion residual |achieved / sum(w) - target|
(newton_kl's non-NA denominator equals the plain one here: no NA rows.)
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
           "greg", "oris", "oris_soft"]


def _returned_resid(w, df, target, method):
    n, W = len(w), float(np.sum(w))
    worst = 0.0
    for v, tv in target.items():
        col = df[v].astype(str).to_numpy()
        for c, t in tv.items():
            obs = float(w[col == c].sum())
            r = abs(t * n - obs) / n if method == "logit" else abs(obs / W - t)
            worst = max(worst, r)
    return worst


def _fixture():
    rng = np.random.default_rng(7)
    n = 60
    df = pd.DataFrame({
        "a": pd.Categorical(rng.choice(["p", "q", "r"], n, p=[.6, .3, .1])),
        "b": pd.Categorical(rng.choice(["s", "t"], n, p=[.8, .2])),
    })
    target = {"a": {"p": .3, "q": .4, "r": .3}, "b": {"s": .5, "t": .5}}
    return df, rng.lognormal(0, 1, n), target


def _run(df, target, method, mode, d, cap):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df, target, method=method, bounds_mode=mode, design_weights=d,
                       max_weight=cap, min_weight=0.0, max_iterations=500,
                       attach_weights=False)


@pytest.mark.parametrize("cap", [4.0, 2.0])
@pytest.mark.parametrize("mode", ["cell", "unit"])
@pytest.mark.parametrize("method", METHODS)
def test_reported_max_error_is_the_returned_residual(method, mode, cap):
    df, d, target = _fixture()
    try:
        out = _run(df, target, method, mode, d, cap)
    except Exception:
        # Only logit stops with an INFEAS error on this fixture.
        assert method == "logit"
        return
    w = np.asarray(out["weights"], dtype=np.float64)
    r = out["result"]
    assert r["max_error"] == pytest.approx(_returned_resid(w, df, target, method),
                                           rel=1e-10, abs=1e-14)
    # The re-gate (greenkhorn, logit) never leaves an OK status above tol_abs, in either
    # mode (ORIS: GH1-T4b; the other solvers' status rules are unchanged).
    if method in ("greenkhorn", "logit"):
        assert r["status"] != 0 or r["max_error"] <= 1e-6


@pytest.mark.parametrize("method", ["raking", "greenkhorn", "sinkhorn", "chebyshev", "greg"])
def test_xxyy_probe_reports_the_returned_error(method):
    df = pd.DataFrame({"g": pd.Categorical(["x", "x", "y", "y"])})
    target = {"g": {"x": .5, "y": .5}}
    out = _run(df, target, method, "unit", np.array([2., 0., 1., 1.]), 1.5)
    w = np.asarray(out["weights"], dtype=np.float64)
    # x = (2, 0): the unit cap leaves x at 1.5 of 4, so the margin misses by 1/14.
    assert out["result"]["max_error"] == pytest.approx(1 / 14, rel=1e-7)
    assert out["result"]["max_error"] == pytest.approx(_returned_resid(w, df, target, method),
                                                       rel=1e-10)
    if method == "greenkhorn":
        assert out["result"]["status"] == 5
