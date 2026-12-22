"""GH1-F14 (leafblower-6g36): max_iterations alone caps every solver, and a run that spends it
without meeting the tolerance returns status 4. Mirror of
tests/testthat/test-budget-status-per-solver.R."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._leafblower import calibrate

METHODS = ["raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl", "greg",
           "oris", "oris_soft"]
# RK_ALG_*: auto and the nine methods.
ALG = {"auto": 0, "oris": 1, "raking": 3, "sinkhorn": 4, "chebyshev": 5, "greg": 6,
       "oris_soft": 8, "greenkhorn": 9, "logit": 10, "newton_kl": 11}
ABS12 = {"absolute": 1e-12}


def _fix(cols, targets, d=None):
    return (pd.DataFrame({k: pd.Categorical([str(v) for v in c]) for k, c in cols.items()}),
            targets, d)


def _p():
    """Infeasible: category t of b occurs only with p."""
    i = np.arange(60)
    return _fix({"a": np.where(i % 10 < 6, "p", np.where(i % 10 < 9, "q", "r")),
                 "b": np.where(i % 5 == 0, "t", "s")},
                {"a": {"p": .3, "q": .4, "r": .3}, "b": {"s": .5, "t": .5}},
                0.5 + ((7 * i) % 11) / 4)


def _g():
    return _fix({"a": ["1"] * 50 + ["2"] * 50, "b": ["x"] * 50 + ["y"] * 50},
                {"a": {"1": .5, "2": .5}, "b": {"x": .8, "y": .2}})


def _r20():
    j = np.arange(20)
    return _fix({"a": j % 5, "b": j // 5},
                {"a": {"0": .6, "1": .1, "2": .1, "3": .1, "4": .1},
                 "b": {str(k): .25 for k in range(4)}})


def _f2():
    i = np.arange(60)
    return _fix({"a": i % 3, "b": i % 4},
                {"a": {"0": .2, "1": .3, "2": .5}, "b": {"0": .1, "1": .2, "2": .3, "3": .4}})


def _run(f, method, B, max_weight=4., convergence=ABS12, **kw):
    df, target, d = f
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df, target, method=method, max_iterations=B, max_weight=max_weight,
                       min_weight=0., design_weights=d, convergence=convergence,
                       attach_weights=False, **kw)["result"]


def _si(r):
    return r["status"], r["iterations"]


@pytest.mark.parametrize("mode", ["cell", "unit"])
@pytest.mark.parametrize("method", METHODS)
def test_t1_one_step_is_one_step_and_status_4(method, mode):
    r = _run(_p(), method, 1, bounds_mode=mode)
    assert _si(r) == (4, 1)
    assert r["convergence_used"]["convergence_reason"] == "budget"


@pytest.mark.parametrize("method,B,cap,mode", [
    ("logit", 60, 4., "cell"), ("chebyshev", 501, 4., "cell"),
    ("greg", 1, 2., "cell"), ("greg", 60, 2., "cell"),
    ("greg", 1, 2., "unit"), ("greg", 60, 2., "unit"),
    ("newton_kl", 2, 4., "cell"), ("newton_kl", 3, 4., "cell")])
def test_t2_no_solver_has_a_step_cap_of_its_own(method, B, cap, mode):
    assert _si(_run(_p(), method, B, max_weight=cap, bounds_mode=mode)) == (4, B)


def test_t3_one_chebyshev_step_leaves_no_room_for_a_warm_start():
    df, target, d = _p()
    resid = max(abs(d[(df[m] == k).to_numpy()].sum() / d.sum() - t)
                for m in target for k, t in target[m].items())
    assert _run(_p(), "chebyshev", 1)["max_error"] == pytest.approx(resid, abs=1e-6)


@pytest.mark.parametrize("levels", [1, 2])
@pytest.mark.parametrize("B", [2, 5, 6, 60])
def test_t3_the_warm_start_of_chebyshev_spends_the_same_budget(B, levels):
    assert _si(_run(_p(), "chebyshev", B, homotopy_levels=levels)) == (4, B)


@pytest.mark.parametrize("B", range(1, 13))
def test_t4_accelerated_runs_never_exceed_max_iterations(B):
    if B <= 10:
        assert _si(_run(_r20(), "raking", B, accelerate=True, max_weight=1.5,
                        convergence={})) == (4, B)
    assert _si(_run(_p(), "greenkhorn", B, accelerate=True, max_weight=20.,
                    convergence={"absolute": 1e-4})) == (4, B)


def test_t5_accelerated_greenkhorn_scores_the_step_that_spends_the_budget():
    kw = dict(accelerate=True, max_weight=20., convergence={"absolute": 1e-6})
    r = _run(_f2(), "greenkhorn", 6, **kw)
    assert _si(r) == (0, 6)
    assert r["max_error"] < 1e-6
    assert _run(_f2(), "greenkhorn", 5, **kw)["status"] == 4


@pytest.mark.parametrize("B,want,reason", [
    (5, (4, 5), "budget"), (40, (4, 40), "budget"), (50, (5, 40), "stall")])
def test_t6_greenkhorn_returns_5_only_before_the_budget(B, want, reason):
    r = _run(_g(), "greenkhorn", B, max_weight=5., convergence={"improvement": 1e-15})
    assert _si(r) == want
    assert r["convergence_used"]["convergence_reason"] == reason


@pytest.mark.parametrize("B,want", [(49, (4, 49)), (50, (4, 50)), (51, (5, 50))])
def test_t7_a_raking_stall_on_the_last_sweep_is_a_spent_budget(B, want):
    assert _si(_run(_r20(), "raking", B, max_weight=1.5, convergence={})) == want


def test_t8_logit_without_progress_on_its_one_step_returns_4():
    f = _fix({"a": ["x", "y", "z", "z"]},
             {"a": {"x": 0.485188010530083, "y": 0.0871913373010638, "z": 0.427620652168853}},
             np.array([3.91436618072739, 5.7399871128625, 0.422937395256525, 0.555009022185958]))
    assert _run(f, "logit", 1, max_weight=2.15577411064878,
                convergence={"absolute": 1e-10})["status"] == 4


def _raw(f, alg, B, **params):
    """Low-level entry: no wrapper check of max_iterations, and method auto is allowed."""
    df, target, d = f
    gid = [np.ascontiguousarray(df[m].cat.codes.to_numpy(), dtype=np.int32) for m in target]
    tg = [np.array([target[m][c] for c in df[m].cat.categories]) for m in target]
    w = np.ones(len(df)) if d is None else d.copy()
    _, w_out, r = calibrate(len(df), len(target), w, gid, [len(t) for t in tg], tg,
                            {"algorithm": ALG[alg], "min_weight": 0., "max_weight": 4.,
                             "tol_abs": 1e-6, "inner_max_iter": B, **params}, None)
    return w_out, r


@pytest.mark.parametrize("B", [0, -1])
@pytest.mark.parametrize("alg", list(ALG))
def test_t9_the_core_rejects_a_budget_below_one(alg, B):
    f = _p()
    w, r = _raw(f, alg, B)
    assert r["status"] == 3
    assert "inner_max_iter (max_iterations) must be >= 1" in r["message"]
    np.testing.assert_array_equal(w, f[2])


@pytest.mark.parametrize("B", [49, 50])
def test_t12_the_retry_of_auto_after_a_last_sweep_stall_is_never_worse(B):
    # metric 6 = marginal_kl, rule 1 = improvement: the default of raking.
    kw = dict(max_weight=1.5, metric=6, rule=1, pct_tol=1e-3)
    df, target, _ = _r20()

    def margin_kl(w):
        return sum(t * np.log(t / (w[(df[m] == k).to_numpy()].sum() / w.sum()))
                   for m in target for k, t in target[m].items())

    w_rk, rk = _raw(_r20(), "raking", B, **kw)
    w_au, au = _raw(_r20(), "auto", B, **kw)
    assert rk["status"] == au["status"] == 4
    assert margin_kl(w_au) <= margin_kl(w_rk)


def test_a_non_finite_chebyshev_iterate_is_status_1_and_names_its_cause():
    # Breaks down for 40 of 40 warm starts that differ by one ulp per weight.
    df = pd.DataFrame({"a": list("111211"), "b": ["1"] * 6})
    with pytest.warns(UserWarning, match="chebyshev: numerical failure, non-finite iterate at step"):
        out = harvest(df, {"a": {"1": .5, "2": .5}, "b": {"1": 1.}}, method="chebyshev",
                      max_iterations=100, max_weight=3., min_weight=0., bounds_mode="unit",
                      convergence={"absolute": 1e-9}, attach_weights=False)
    assert out["result"]["status"] == 1
    assert out["result"]["convergence_used"]["convergence_reason"] == "failed"
    assert np.isfinite(out["weights"]).all()
