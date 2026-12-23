"""GH1-F45: scale-and-trim sweeps with a guarded SQUAREM between them (mirror of the GH1-F45 tests in
tests/testthat/test-raking.R)."""

import inspect
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_budget_status_per_solver import _capped, _r20

(G, TG, _), _, _ = _capped(2.)
UNMET = {"a": dict(zip("01234", (.1, .1, .1, .1, .6))), "b": dict(zip("01234", (.6, .1, .1, .1, .1))),
         "c": TG["c"]}


def _fit(df, targets, cap=2., **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, targets, method="raking", max_weight=cap, attach_weights=False,
                      **{"min_weight": 0., **kw})
    return np.asarray(out["weights"], dtype=float), out["result"]


def test_accelerated_and_marginal_kl_by_default():
    assert inspect.signature(harvest).parameters["accelerate"].default is None
    (w, r), (w_on, r_on), (_, r_off) = _fit(G, TG), _fit(G, TG, accelerate=True), _fit(G, TG, accelerate=False)
    assert r["convergence_used"]["metric"] == "marginal_kl"
    assert r["status"] == r_on["status"] == r_off["status"] == 0
    assert np.array_equal(w, w_on) and r["iterations"] == r_on["iterations"] < r_off["iterations"] / 2


@pytest.mark.parametrize("accelerate", [1, "True", [True, True], np.nan])
def test_accelerate_takes_true_false_or_none_only(accelerate):
    with pytest.raises(ValueError, match="accelerate must be"):
        harvest(G, TG, method="raking", accelerate=accelerate)


def test_both_forms_fit_better_out_of_reach():
    assert _fit(G, UNMET)[1]["margin_kl"] < .5320
    assert _fit(G, UNMET, accelerate=False)[1]["margin_kl"] < .5306


def test_the_scheduler_orders_the_accelerated_sweeps():
    a, b = (_fit(G, UNMET, accelerate=True, scheduler=s)[1]["iterations"] for s in ("greedy", "round_robin"))
    assert a != b


def test_sor_is_gone():
    with pytest.raises(TypeError, match="sor"):
        harvest(G, TG, method="raking", sor={"omega": 1.3})


@pytest.mark.parametrize("accelerate", [None, False])
def test_a_run_without_a_solution_ends_when_its_fit_is_flat(accelerate):
    df, tg, _ = _r20()
    r = _fit(df, tg, 1.5, accelerate=accelerate, max_iterations=50)[1]
    assert (r["status"], r["iterations"]) == (5, 10)


def test_an_absolute_tolerance_does_not_keep_an_unsolvable_run_alive():
    r = _fit(G, UNMET, convergence={"absolute": 1e-8, "metric": "marginal_kl"})[1]
    assert r["status"] == 5 and r["iterations"] < 50


def test_a_sweep_keeps_the_total_when_only_a_target_of_0_has_room():
    df = pd.DataFrame({"g": ["A", "A", "B", "B", None, None], "h": ["x", "y"] * 3})
    w, _ = _fit(df, {"g": {"A": 0., "B": 1.}, "h": {"x": .7, "y": .3}}, 1.2, min_weight=.2, max_iterations=1)
    np.testing.assert_allclose(w, [1.2, .48, 1.2, .96, 1.2, .96], rtol=1e-12)


def test_no_jump_from_a_factor_that_is_not_finite():
    tiny = np.where(G["a"] == "0", 1e-310, 1.)
    w = {(k, a): _fit(G, TG, design_weights=d, max_iterations=3, accelerate=a)[0]
         for k, d in (("tiny", tiny), ("one", None)) for a in (True, False)}
    assert np.array_equal(w["tiny", True], w["tiny", False])
    assert not np.array_equal(w["one", True], w["one", False])


def test_a_jump_leaves_mass_in_every_cell_that_has_some():
    df = pd.DataFrame({"a": list("233322223213"), "b": list("222222122111")})
    d = 10. ** -np.array([0, 5.5, 128.4, 0, 252.4, 1.2, 228, 160, 302.8, 46.3, 19.2, 167.5])
    tg = {"a": {"1": .01, "2": .71, "3": .28}, "b": {"1": .59, "2": .41}}
    assert _fit(df, tg, 8., design_weights=d)[1]["status"] == 0


def test_greedy_keeps_its_errors_after_a_rejected_jump():
    n = [5, 3, 2, 8, 9, 5, 2, 2, 4]
    df = pd.DataFrame({"a": np.repeat(list("123") * 3, n), "b": np.repeat(list("111222333"), n)})
    tg = {"a": {"1": .08, "2": .03, "3": .89}, "b": {"1": .71, "2": .17, "3": .12}}
    w = {(b, a): _fit(df, tg, 1.8, max_iterations=b, scheduler="greedy", accelerate=a)[0]
         for b, a in ((2, True), (3, True), (4, True), (3, False))}
    assert np.array_equal(w[3, True], w[2, True])  # sweep 3 is rejected
    assert np.array_equal(w[4, True], w[3, False])


def test_a_jump_does_not_undo_the_growth_of_a_tiny_mass():
    df = pd.DataFrame({"a": list("422552531256"), "b": list("523312436564"), "c": list("231111231113")})
    y = np.array([.2, .8, 1, .5, .2, .6, .5, .4, .7, 5.6, .6, .7])
    tg = {v: {k: y[df[v] == k].sum() / y.sum() for k in sorted(set(df[v]))} for v in df}
    d = np.array([.9, 1e-37, 1, 1, 1, 1, 2, 1, 1, 1e-187, .8, .8])
    assert _fit(df, tg, 20., design_weights=d)[1]["status"] == 0


def test_a_shorter_jump_replaces_one_that_could_move_away_from_the_solutions():
    df = pd.DataFrame({"a": list("141326551255"), "b": list("333355461451")})
    tg = {"a": {"1": .32, "2": .28, "3": .04, "4": .01, "5": .29, "6": .06},
          "b": {"1": .16, "3": .31, "4": .39, "5": .11, "6": .03}}
    d = np.array([.8, 3, .6, 1, .7, .9, .9, 2, 2, 1e-89, .9, 1e-157])
    assert _fit(df, tg, 3., design_weights=d)[1]["status"] == 0
