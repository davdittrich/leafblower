"""GH1-F108: what a run does with its tolerance. Python mirror of tests/testthat/test-tolerance-stop.R."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest


def _run(df, tg, method, conv, cap, budget=500):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df, tg, method=method, max_weight=cap, min_weight=0, max_iterations=budget,
                       convergence=conv, attach_weights=False)["result"]


def _slow(n=60):
    """A solvable problem with a slow mode near 1e-14."""
    r = np.random.default_rng(36)
    d = {k: r.integers(0, m, n) for k, m in (("a", 2), ("b", 5), ("c", 5))}
    w = np.exp(r.normal(size=2)[d["a"]] + r.normal(size=5)[d["c"]])
    for _ in range(300):
        w = np.minimum(w * n / w.sum(), 1.6)
    df = pd.DataFrame({k: pd.Series([k + str(i) for i in v], dtype=object) for k, v in d.items()})
    df.loc[r.choice(n, 15, replace=False), "b"] = None
    tg = {}
    for k in df:
        t = pd.Series(w).groupby(df[k]).sum()
        tg[k] = (t / t.sum()).to_dict()
    return df, tg


_D = pd.DataFrame({"a": ["x"] * 18 + ["y"] * 2, "b": ["p", "q"] * 10})
_FAR = {"a": {"x": .2, "y": .8}, "b": {"p": .5, "q": .5}}
_NEAR = {"a": {"x": .8, "y": .2}, "b": {"p": .5, "q": .5}}


@pytest.mark.parametrize("rule", ["improvement", "plateau"])
@pytest.mark.parametrize("metric", ["max_err", "mean_err", "grake_norm", "l1_weight"])
def test_a_history_rule_fires_on_an_exact_fit(metric, rule):
    r = _run(*_slow(), "oris", {"metric": metric, "rule": rule}, 1.6)
    assert r["status"] == 0 and r["max_error"] < 1e-6


@pytest.mark.parametrize("metric", ["max_err", "mean_err", "kl", "chi2", "grake_norm"])
@pytest.mark.parametrize("method, status", [("oris", 6), ("sinkhorn", 5)])
def test_a_tolerance_that_no_weights_meet_ends_the_run(method, status, metric):
    r = _run(_D, _FAR, method, {"metric": metric, "absolute": 1e-6}, 3)
    assert r["status"] == status and r["iterations"] < 100


@pytest.mark.parametrize("tg", [_FAR, _NEAR])
@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn", "newton_kl", "logit", "greg", "chebyshev"])
def test_the_result_names_the_tolerance_of_the_run(method, tg):
    tol = lambda conv: _run(_D, tg, method, conv, 3)["convergence_used"]["tol"]
    assert tol({"metric": "max_err", "absolute": 1e-8}) == 1e-8
    assert tol({"metric": "max_err", "rule": "threshold", "tol": 0}) == 1e-6
    direct = method in ("newton_kl", "logit", "greg", "chebyshev")
    assert tol({"metric": "max_err"}) == (1e-6 if direct else 1e-3)


@pytest.mark.parametrize("method", ["oris", "sinkhorn"])
def test_the_proof_counts_the_bins_that_chi2_leaves_out(method):
    # The weights 7e-11, 7e-11 and the rest in z meet every chi2 tolerance, although x and y miss their targets.
    df = pd.DataFrame({"a": ["x", "y"] + ["z"] * 18})
    tg = {"a": {"x": 2.5e-12, "y": 4.5e-12, "z": 1 - 7e-12}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(df, tg, method=method, min_weight=7e-11, max_weight=3, attach_weights=False,
                    convergence={"metric": "chi2", "absolute": 1e-28})["result"]
    assert r["status"] == 4


@pytest.mark.parametrize("tg", [_FAR, _NEAR])
@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn"])
def test_a_run_with_two_thresholds_reports_the_one_it_uses(method, tg):
    for rel, absolute in ((.1, .001), (.001, .1)):
        for both, want in (("all", .001), ("any", .1)):
            conv = {"metric": "max_err", "rule": "threshold", "improvement": rel, "absolute": absolute, "stop_when": both}
            assert _run(_D, tg, method, conv, 3)["convergence_used"]["tol"] == want
