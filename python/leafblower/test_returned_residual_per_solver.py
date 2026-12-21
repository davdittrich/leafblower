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
        assert out["result"]["status"] in (5, 1), m
        assert w.max() <= 1.5 + 1e-9, m
        assert w[1] == 0.0, m
        assert out["result"]["max_error"] == pytest.approx(_returned_resid(w, df, tg, m),
                                                           rel=1e-10, abs=1e-14), m


@pytest.mark.parametrize("levels", [3, 5])
@pytest.mark.parametrize("method", ["oris", "oris_soft"])
def test_1e_homotopy_meets_targets(method, levels):
    o = _run1e(method, homotopy_levels=levels, homotopy_start_factor=2.0,
               homotopy_end_factor=1.0)
    # ORIS leaves sum(w) within its 1e-8 convergence band of n (measured: -2.6e-8 at 3 levels)
    _expect_1e_met(o, method, 0.0, sum_tol=1e-7)
    assert int(o[1]["homotopy_levels_used"]) == levels


# --- bit-identity guard (7.3): reference from an unchanged af49888 Python build ----
# guard_cases()/guard_run() are imported by data-raw/unit_box_guard.py.

def guard_cases():
    both = ["cell", "unit"]
    cases = {}

    def add(name, df, tg, d, cap, lo, modes, methods=METHODS):
        for mode in modes:
            cases[f"{name}|cap{cap:g}|{mode}"] = dict(df=df, tg=tg, d=d, cap=cap, lo=lo,
                                                      mode=mode, methods=methods)

    df, d, tg = _fixture()
    for cap in (4.0, 2.0):
        add("s2c", df, tg, d, cap, 0.0, both)
    rng = np.random.default_rng(5)
    n = 400
    d1 = pd.DataFrame({"a": pd.Categorical(rng.choice(["1", "2", "3"], n)),
                       "b": pd.Categorical(rng.choice(["1", "2"], n))})
    add("d1", d1, {"a": {"1": .4, "2": .4, "3": .2}, "b": {"1": .6, "2": .4}}, None, 5.0, 0.2, both)
    # loaded by path: an installed (non-editable) package has no test modules
    import importlib.util
    sp = importlib.util.spec_from_file_location(
        "solver_parity_fixture", os.path.join(os.path.dirname(__file__), "test_solver_parity.py"))
    parity = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(parity)
    _A, _B = parity._A, parity._B
    pf = pd.DataFrame({"a": pd.Categorical(_A), "b": pd.Categorical(_B)})
    dpar = 1.0 + (np.arange(1, 301) % 3)
    for cap in (1.5, 5.0):
        add("parity", pf, {"a": {"x": .3, "y": .3, "z": .4}, "b": {"p": .5, "q": .5}},
            dpar, cap, 0.0, both)
    e_df, e_d, e_tg = _fix1e()
    dpos = np.where(e_d == 0, 1.0, e_d)
    for cap in (3.0, 2.2):
        add("1e-pos", e_df, e_tg, dpos, cap, 0.0, both)
        add("1e-mixed", e_df, e_tg, e_d, cap, 0.0, ["cell"])
    add("raw-inf", pd.DataFrame({"g": pd.Categorical(["x", "x", "y", "y"])}),
        {"g": {"x": .5, "y": .5}}, np.ones(4), float("inf"), 1e301, both, ["raking", "oris"])
    return cases


def guard_run(cs, m):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = harvest(cs["df"], cs["tg"], method=m, bounds_mode=cs["mode"],
                          design_weights=cs["d"], max_weight=cs["cap"], min_weight=cs["lo"],
                          max_iterations=500, attach_weights=False)
    except Exception as e:  # noqa: BLE001 - the verdict (kind and message) is the datum
        return {"kind": "error", "message": str(e)}
    r = out["result"]
    return {"kind": "ok", "weights": np.asarray(out["weights"], dtype=np.float64),
            "status": int(r["status"]), "iterations": int(r["iterations"])}


GUARD_REF = os.path.join(os.path.dirname(__file__), "test_data", "unit_box_guard_af49888.npz")


def test_unit_box_guard_matches_af49888():
    ref = np.load(GUARD_REF, allow_pickle=False)
    cases = guard_cases()
    assert sorted(set(k.rsplit("#", 1)[0] for k in ref.files)) == sorted(
        f"{nm}#{m}" for nm, cs in cases.items() for m in cs["methods"])
    for nm, cs in cases.items():
        for m in cs["methods"]:
            key = f"{nm}#{m}"
            got = guard_run(cs, m)
            assert str(ref[key + "#kind"]) == got["kind"], key
            if got["kind"] == "error":
                assert str(ref[key + "#message"]) == got["message"], key
            else:
                assert np.array_equal(ref[key + "#weights"], got["weights"]), key
                assert int(ref[key + "#status"]) == got["status"], key
                assert int(ref[key + "#iterations"]) == got["iterations"], key
    raw = [k for k in ref.files if k.startswith("raw-inf") and k.endswith("raking#message")]
    assert raw and all("sum(L_c)" in str(ref[k]) for k in raw)
