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
    # GH1-F15: the zero row sits at 0, so x holds 1.5 of the 2 it needs and the problem is
    # infeasible in the box. Each solver reports its own best (no common value).
    assert out["result"]["max_error"] == pytest.approx(_returned_resid(w, df, target, method),
                                                       rel=1e-10)
    assert out["result"]["status"] in (5, 1)
    assert w.max() <= 1.5 + 1e-9
    assert w[1] == 0.0


# ---------------------------------------------------------------------------
# GH1-F15 (leafblower-1yck): the unit-mode cell box counts only rows with design
# weight above 0 at max_weight (mirror of the F15 blocks of the R test file).
# ---------------------------------------------------------------------------

def _fix1e():
    a = list("zxyyxyxyzyyxxxzxxyzy")
    b = list("qppqqppqqppq" + "ppppppp" + "q")
    df = pd.DataFrame({"a": pd.Categorical(a), "b": pd.Categorical(b)})
    d = np.array([0.288712, 0, 1.17607, 1.92791, 0.203197, 0, 0.679617, 5.09518, 0.58001,
                  1.69925, 6.2803, 0, 1.34987, 0.737812, 2.23477, 0.65633, 0.797933,
                  2.74422, 0, 0.569233])
    tg = {"a": {"x": 0.30906219, "y": 0.44109519, "z": 0.24984262},
          "b": {"p": 0.6762515, "q": 0.3237485}}
    return df, d, tg


def _run1e(m, lo=0.0, mode="unit", **kw):
    df, d, tg = _fix1e()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=m, bounds_mode=mode, design_weights=d, max_weight=3.0,
                      min_weight=lo, max_iterations=500, convergence={"absolute": 1e-8},
                      attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=np.float64), out["result"], df, d, tg


def _expect_1e_met(o, m, zero_at, sum_tol=1e-9):
    w, r, df, d, tg = o
    assert r["status"] == 0, m
    assert r["max_error"] < 1e-6, m
    assert _returned_resid(w, df, tg, m) < 1e-6, m
    assert w.max() <= 3 + 1e-9, m
    np.testing.assert_allclose(w[d == 0], zero_at, atol=1e-9, rtol=0)
    assert abs(w.sum() - 20) < 20 * sum_tol, m


MET_METHODS = ["raking", "sinkhorn", "oris", "oris_soft", "chebyshev", "logit"]


@pytest.mark.parametrize("method", MET_METHODS)
def test_1e_unit_box_counts_supported_rows(method):
    _expect_1e_met(_run1e(method), method, 0.0)


@pytest.mark.parametrize("method", ["greenkhorn", "greg"])
def test_1e_unit_exit_invariants(method):
    w, r, df, d, tg = _run1e(method)
    assert w.max() <= 3 + 1e-9
    np.testing.assert_allclose(w[d == 0], 0.0, atol=1e-12)
    assert r["max_error"] == pytest.approx(_returned_resid(w, df, tg, method), rel=1e-10, abs=1e-14)
    if method == "greg":
        assert abs(w.sum() - 20) < 1e-9


@pytest.mark.parametrize("method", MET_METHODS)
def test_1e_unit_min_weight_floor(method):
    o = _run1e(method, lo=0.2)
    _expect_1e_met(o, method, 0.2)
    assert o[0].min() >= 0.2 - 1e-9


def test_1e_greenkhorn_min_weight_invariants():
    w, r, df, d, tg = _run1e("greenkhorn", lo=0.2)
    assert w.max() <= 3 + 1e-9
    assert r["max_error"] == pytest.approx(_returned_resid(w, df, tg, "greenkhorn"), rel=1e-10, abs=1e-14)


def test_newton_kl_returns_zero_rows_at_zero():
    w, r, df, d, tg = _run1e("newton_kl", lo=0.2)
    np.testing.assert_allclose(w[d == 0], 0.0, atol=1e-12)


@pytest.mark.parametrize("mode", ["cell", "unit"])
@pytest.mark.parametrize("method", METHODS)
def test_zero_cell_is_a_point_box(method, mode):
    df = pd.DataFrame({"a": pd.Categorical(["x"] * 10 + ["y"] * 10),
                       "b": pd.Categorical((["p"] * 5 + ["q"] * 5) * 2)})
    d = np.array([0.7, 1.3, 0.9, 1.8, 0.6, 1.1, 1.6, 1.2, 0.8, 1.4, 0.5, 1.9, 1.0, 0.75,
                  1.25] + [0.0] * 5)
    tg = {"a": {"x": .5, "y": .5}, "b": {"p": .5, "q": .5}}
    w = np.asarray(_run(df, tg, method, mode, d, 4.0)["weights"], dtype=np.float64)
    assert not np.isnan(w).any()
    assert abs(w.sum() - 20) < 1e-9
    np.testing.assert_allclose(w[d == 0], 0.0, atol=1e-12)


def _xxyy():
    return (pd.DataFrame({"g": pd.Categorical(["x", "x", "y", "y"])}),
            {"g": {"x": .5, "y": .5}})


@pytest.mark.parametrize("method", METHODS)
def test_unit_capacity_below_n_stops_at_entry(method):
    df, tg = _xxyy()
    d = np.array([1., 0., 1., 0.])
    with pytest.raises(RuntimeError, match=r"sum\(U_c\)=3 < n=4"):
        _run(df, tg, method, "unit", d, 1.5)
    out = _run(df, tg, method, "cell", d, 1.5)
    assert out["result"]["status"] == (1 if method == "newton_kl" else 0)
    np.testing.assert_allclose(out["weights"], [2, 0, 2, 0])


@pytest.mark.parametrize("method", METHODS)
def test_newton_kl_class_entry_rejection(method):
    df = pd.DataFrame({"g": pd.Categorical(["x"] * 20)})
    tg = {"g": {"x": 1.0}}
    d = np.array([2., 0.] + [1.] * 18)
    with pytest.raises(RuntimeError, match=r"sum\(U_c\)=19.38"):
        _run(df, tg, method, "unit", d, 1.02)
    assert _run(df, tg, method, "cell", d, 1.02)["result"]["status"] == 0


def test_xxyy_logit_margin_certificate_and_oris_reports_best():
    df, tg = _xxyy()
    d = np.array([2., 0., 1., 1.])
    with pytest.raises(RuntimeError, match="infeasible"):
        _run(df, tg, "logit", "unit", d, 1.5)
    for m in ["oris", "oris_soft"]:
        out = _run(df, tg, m, "unit", d, 1.5)
        w = np.asarray(out["weights"], dtype=np.float64)
        assert out["result"]["status"] == 6, m
        assert w.max() <= 1.5 + 1e-9, m
        assert w[1] == 0.0, m
        assert out["result"]["max_error"] == pytest.approx(_returned_resid(w, df, tg, m),
                                                           rel=1e-10, abs=1e-14), m


@pytest.mark.parametrize("levels", [3, 5])
@pytest.mark.parametrize("method", ["oris", "oris_soft"])
def test_1e_homotopy_meets_targets(method, levels):
    o = _run1e(method, homotopy_levels=levels, homotopy_start_factor=2.0)
    # ORIS leaves sum(w) within its 1e-8 convergence band of n (measured: -2.6e-8 at 3 levels)
    _expect_1e_met(o, method, 0.0, sum_tol=1e-7)
    assert int(o[1]["homotopy_levels_used"]) == levels


def test_raw_inf_max_weight_reaches_preentry_as_inf():
    # max_weight = +Inf reaches preentry as Inf, not as the 1e300 sentinel
    df = pd.DataFrame({"g": pd.Categorical(["x", "x", "y", "y"])})
    for m in ("raking", "oris"):
        for mode in ("cell", "unit"):
            with warnings.catch_warnings(), pytest.raises(RuntimeError, match=r"sum\(L_c\)"):
                warnings.simplefilter("ignore")
                harvest(df, {"g": {"x": .5, "y": .5}}, method=m, bounds_mode=mode,
                        design_weights=np.ones(4), max_weight=float("inf"), min_weight=1e301,
                        max_iterations=500, attach_weights=False)


# ---------------------------------------------------------------------------
# GH1-F13 (leafblower-hbjr): the status-0 gate on the returned weights reads the
# solver's real last weight change for metric l1_weight, never a default 0 (mirror
# of the F13 blocks of the R test file).
# ---------------------------------------------------------------------------

_L1 = {"metric": "l1_weight", "rule": "threshold", "tol": 1e-6}


def _f13(method, conv, cap=5.0, it=500, **kw):
    df, d, tg = _fixture()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=method, bounds_mode="cell", design_weights=d,
                      max_weight=cap, min_weight=0.0, max_iterations=it, convergence=conv,
                      attach_weights=False, **kw)
    return out["result"]


@pytest.mark.parametrize("method", ["oris", "oris_soft"])
def test_f13_gate_oris_family(method):
    # GH #1 T4b: after 10 sweeps the smallest change of one sweep is above the tolerance
    r = _f13(method, {"pct": 1e-3}, 2.0, 10)
    assert r["status"] == 4
    assert r["l1_weight_change"] > 1e-6


def test_f13_gate_guards():
    r = _f13("greg", _L1)   # greg ends status 1 here: the invariant is the guard
    assert r["status"] != 0 or r["max_error"] < 1e-6
    assert _f13("raking", _L1)["status"] == 0
    assert _f13("oris", _L1)["status"] == 0
    assert _f13("raking", _L1, 2.0)["status"] == 5


@pytest.mark.parametrize("method", ["greg", "newton_kl", "logit"])
def test_f13_untracked_solver_reports_max_err(method):
    assert _f13(method, _L1)["convergence_used"]["metric"] == "max_err"


@pytest.mark.parametrize("method", ["chebyshev", "greenkhorn"])
def test_f13_untracked_guards(method):
    assert _f13(method, _L1)["convergence_used"]["metric"] == "max_err"


def test_f13_flat_raking_best_error_is_the_change():
    r = _f13("raking", {"metric": "l1_weight", "rule": "threshold", "tol": 1e-12}, 5.0, 1,
             accelerate=False)
    assert r["status"] == 4
    assert r["best_error"] == pytest.approx(r["l1_weight_change"], rel=1e-12)
    r = _f13("raking", _L1, 5.0, 500, accelerate=False)   # best at a non-final check
    assert r["status"] == 0
    assert r["best_error"] == pytest.approx(r["l1_weight_change"], rel=1e-12)
    assert r["best_iter"] == r["iterations"]
    r = _f13("raking", {"metric": "l1_weight", "rule": "threshold", "tol": 1e-12}, 5.0, 1,
             accelerate=True)                              # SRAA guard
    assert r["best_error"] == pytest.approx(r["l1_weight_change"], rel=1e-12)


# --- raw calibrate: AUTO and logit's tolerance ------------------------------

def _raw(algorithm, cap, w0_from_d=True, **params):
    from leafblower._leafblower import calibrate
    df, d, tg = _fixture()
    n = len(df)
    ids, cc, tl = [], [], []
    for v, tv in tg.items():
        cats = list(tv)
        ids.append(np.ascontiguousarray(pd.Categorical(df[v].astype(str), categories=cats).codes.astype(np.int32)))
        cc.append(len(cats))
        tl.append(np.asarray([tv[c] for c in cats], dtype=np.float64))
    p = {"algorithm": algorithm, "max_weight": cap, "min_weight": 0.0, "inner_max_iter": 500,
         "bounds_mode": 0, "stop_when": 0}
    p.update(params)
    _s, w, r = calibrate(n, len(ids), d * n / d.sum(), ids, cc, tl, p, lambda m: None)
    return r


RK_ALG_ORIS, RK_ALG_LOGIT, RK_ALG_NEWTON_KL = 1, 10, 11
RK_ALG_AUTO = 0
RK_METRIC_MAX_ERR, RK_METRIC_L1_WEIGHT = 0, 5


def test_f13_raw_auto_pct_gate_demotes_oris():
    r = _raw(RK_ALG_AUTO, 2.0, metric=RK_METRIC_L1_WEIGHT, rule=2, pct_tol=1e-3,
             inner_max_iter=10)
    assert r["algorithm_used"] == RK_ALG_ORIS
    assert r["status"] == 4


def test_f13_raw_auto_retry_reports_max_err():
    # a fixture where AUTO keeps the retry: marginal_kl ranks the two runs (GH #1 T4b)
    from leafblower.test_oris_best_reached import _KEEP, _keep
    from leafblower.test_oris_best_reached import _raw as _raw_calibrate
    _, r, _ = _raw_calibrate(_keep(), algorithm=RK_ALG_AUTO, inner_max_iter=50,
                             **{**_KEEP, "metric": RK_METRIC_L1_WEIGHT})
    assert r["algorithm_used"] == RK_ALG_NEWTON_KL
    assert r["convergence_metric"] == RK_METRIC_MAX_ERR


@pytest.mark.parametrize("tol_abs", [0.1, 1e-3])
@pytest.mark.parametrize("metric", [RK_METRIC_MAX_ERR, RK_METRIC_L1_WEIGHT])
def test_f13_raw_logit_honors_configured_tolerance(metric, tol_abs):
    # pct_tol 0: the default 0.001 would make the effective tolerance 0.001
    r = _raw(RK_ALG_LOGIT, 6.0, metric=metric, rule=0, pct_tol=0.0, absolute_tol=1e-12,
             tol_abs=tol_abs)
    assert r["status"] != 0 or r["max_error"] < 1e-12


def test_f13_raw_logit_legacy_tol_stays_when_it_is_the_effective_one():
    r = _raw(RK_ALG_LOGIT, 6.0, metric=RK_METRIC_MAX_ERR, rule=0, tol_abs=1e-3,
             absolute_tol=1e-12)   # default pct_tol 0.001 -> effective tolerance 0.001
    assert r["status"] == 0


# --- accelerated raking judges, counts, adapts and publishes the iterate it keeps ---

def _f13_8(conv, it=80, **kw):
    cols = {"a": "01100000", "b": "01100101", "c": "01000101"}
    t = {"a": 3 / 35, "b": 3 / 7, "c": 2 / 5}
    df = pd.DataFrame({k: pd.Categorical(list(s), categories=["0", "1"]) for k, s in cols.items()})
    tg = {k: {"0": 1 - t[k], "1": t[k]} for k in cols}
    d = np.array([1., 2., 128., 128., 64., 16., 8., 512.])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method="raking", accelerate=True, design_weights=d,
                      min_weight=0.0, max_weight=100.0, bounds_mode="cell", max_iterations=it,
                      convergence=conv, attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=np.float64), out["result"], df, tg


def _cell_l1(w1, w0, df):
    key = df.astype(str).agg("|".join, axis=1).to_numpy()
    return sum(abs(w1[key == k].sum() - w0[key == k].sum()) for k in set(key)) / len(w1)


def _mean_resid(w, df, tg):
    res = []
    for v, tv in tg.items():
        col = df[v].astype(str).to_numpy()
        res.append(max(abs(w[col == c].sum() / w.sum() - t) for c, t in tv.items()))
    return float(np.mean(res))


_T1C = {"metric": "l1_weight", "rule": "improvement", "pct": 0.165, "absolute": 0.0034,
        "stop_when": "all"}
_T2C = _L1


@pytest.mark.parametrize("conv", [_T1C, _T2C])
def test_f13_sraa_reverted_step_is_dropped(conv):
    w12 = _f13_8(_T2C, 12)[0]
    w, r, df, _ = _f13_8(conv)
    assert r["status"] == 5 and r["iterations"] == 13
    assert r["l1_weight_change"] == pytest.approx(0.0017744451, rel=1e-6)
    assert r["l1_weight_change"] == pytest.approx(_cell_l1(w, w12, df), rel=1e-6)


def test_f13_sraa_budget_exit_after_revert_publishes_restored_iterate():
    w12, r12, df, _ = _f13_8(_T2C, 12)
    w11 = _f13_8(_T2C, 11)[0]
    assert r12["status"] == 4 and r12["iterations"] == 12
    assert r12["l1_weight_change"] == pytest.approx(_cell_l1(w12, w11, df), rel=1e-6)
    assert r12["l1_weight_change"] == pytest.approx(0.009281860848, rel=1e-6)


def test_f13_sraa_best_error_pairs_with_kept_weights():
    w, r, df, tg = _f13_8({"metric": "mean_err", "rule": "plateau", "tol": 1e-3}, 200)
    assert r["status"] == 0
    assert r["best_iter"] < r["iterations"]
    assert _mean_resid(w, df, tg) < 1e-12


def test_f13_sraa_adaptive_sor_adapts_from_kept_sweeps_only():
    _, r, _, _ = _f13_8(_T1C, sor={"auto": True})
    assert r["status"] == 5 and r["iterations"] == 13
    assert r["l1_weight_change"] == pytest.approx(0.002163383735, rel=1e-6)
    _, r, _, _ = _f13_8(_T2C, sor={"auto": True})
    assert r["status"] == 5 and r["iterations"] == 71 and r["best_iter"] == 64
    assert r["l1_weight_change"] == pytest.approx(0.001669160874, rel=1e-6)


# GH #1 F18: homotopy_end_factor is removed; the last level is exactly max_weight and
# the preentry capacity check reads max_weight.
def _f18_data(n=300):
    rng = np.random.default_rng(5)
    df = pd.DataFrame({
        "a": pd.Categorical(rng.choice(["x", "y"], n)),
        "b": pd.Categorical(rng.choice(["p", "q"], n)),
        "cc": pd.Categorical(rng.choice(["m", "o"], n)),
    })
    tg = {"a": {"x": .5, "y": .5}, "b": {"p": .5, "q": .5}, "cc": {"m": .5, "o": .5}}
    return df, tg


@pytest.mark.parametrize("method", ["oris", "oris_soft"])
def test_f18_capacity_below_n_stops_at_preentry(method):
    df, tg = _f18_data()
    with warnings.catch_warnings(), pytest.raises(RuntimeError, match=r"sum\(U_c\)=240 < n=300"):
        warnings.simplefilter("ignore")
        harvest(df, tg, method=method, max_weight=0.8, homotopy_levels=3,
                homotopy_start_factor=2.0, attach_weights=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method="oris", max_weight=1.2, homotopy_levels=3,
                      homotopy_start_factor=2.0, attach_weights=False)
    assert out["result"]["status"] == 0


def test_f18_last_level_is_exactly_max_weight():
    df, tg = _f18_data()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method="oris", max_weight=3.0, homotopy_levels=3,
                      homotopy_start_factor=49.0, attach_weights=False)
    assert out["result"]["homotopy_final_factor"] == 1.0


def test_f18_end_factor_argument_removed():
    df, tg = _f18_data()
    with pytest.raises(TypeError, match="homotopy_end_factor"):
        harvest(df, tg, method="oris", max_weight=3.0, homotopy_levels=3,
                homotopy_end_factor=1.5, attach_weights=False)


def test_f18_min_weight_above_tightest_level_rejected():
    df, tg = _f18_data()
    with pytest.raises(ValueError, match="invalid arguments"):
        harvest(df, tg, method="oris", min_weight=0.9, max_weight=3.0, homotopy_levels=3,
                homotopy_start_factor=0.2, attach_weights=False)
