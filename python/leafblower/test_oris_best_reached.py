"""GH1-T4b (leafblower-5gyp.11): oris returns the best fit it reached.

Python mirror of tests/testthat/test-oris-best-reached.R. Data come from numpy's generator, so
the numbers differ from the R file; the properties are the same.
"""
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._leafblower import calibrate
from leafblower.test_helpers import cr_d5, gen_small, score_slack, solver_kl, solver_mkl


def _keep(seed=1):
    rng, n = np.random.default_rng(seed), 300
    G = [rng.integers(0, 5, n).astype(np.int32) for _ in range(5)]
    return n, G, [np.array([.7, .075, .075, .075, .075])] * 5


def _raw(f, d=None, **params):
    n, G, T = f
    log = []
    _, w, r = calibrate(n, len(G), np.ones(n) if d is None else d, G, [len(t) for t in T], T,
                        params, log.append)
    return w, r, log


@pytest.fixture(scope="module")
def gen():
    return gen_small()


@pytest.mark.parametrize("method", ["oris"])
@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
def test_larger_budget_never_returns_a_worse_fit(gen, method, bounds_mode):
    d, tg, G, T = gen
    slack, prev = score_slack(len(d), len(tg)), np.inf
    for b in (10, 35, 150, 300, 1000, 2000):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = harvest(d, tg, method=method, max_weight=4, min_weight=0, max_iterations=b,
                        bounds_mode=bounds_mode,
                        convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-12},
                        attach_weights=False)
        s = solver_mkl(r["weights"], G, T)
        assert abs(s - r["result"]["best_error"]) <= slack, b
        assert s <= prev + slack, b
        prev = s


def test_early_stop_above_the_tolerance_is_status_6(gen):
    d, tg, _, _ = gen
    with pytest.warns(UserWarning, match=r"^leafblower: oris best reached in \d+ iterations "
                                         r"\(best at iteration \d+\); marginal_kl=.* misses the tolerance$"):
        r = harvest(d, tg, method="oris", max_weight=4, min_weight=0, max_iterations=2000,
                    attach_weights=False)["result"]
    assert r["status"] == 6
    assert r["iterations"] < 2000
    assert r["convergence_used"]["convergence_reason"] == "best_reached"


@pytest.mark.parametrize("bounds_mode", [0, 1])
def test_auto_drops_a_worse_retry(bounds_mode):
    f = _keep(36)  # grake_norm 1.56 for oris, 1.81 for newton_kl
    p = dict(inner_max_iter=50, max_weight=5., metric=4, bounds_mode=bounds_mode)
    w, r, _ = _raw(f, algorithm=0, **p)
    w_oris, r_oris, _ = _raw(f, algorithm=1, **p)
    assert (r["algorithm_used"], r["status"]) == (1, r_oris["status"])
    np.testing.assert_array_equal(w, w_oris)


_KEEP = dict(max_weight=130., min_weight=0., metric=6, rule=0, pct_tol=1e-12)


def test_auto_keeps_a_better_retry():
    f = _keep()
    w, r, _ = _raw(f, algorithm=0, inner_max_iter=50, **_KEEP)
    w_oris, _, _ = _raw(f, algorithm=1, inner_max_iter=50, **_KEEP)
    assert r["algorithm_used"] == 11
    assert solver_mkl(w, *f[1:]) < solver_mkl(w_oris, *f[1:])
    assert w.max() <= 130


def test_auto_does_not_retry_a_proven_best_fit(gen):
    # GH1-F116: with marginal_kl, status 6 of oris is the best fit within .1%.
    _, _, G, T = gen
    f = (len(G[0]), [g.astype(np.int32) for g in G], T)
    p = dict(inner_max_iter=2000, max_weight=4., min_weight=0., verbose=1)
    w, r, log = _raw(f, algorithm=0, **p)
    w_oris, r_oris, _ = _raw(f, algorithm=1, **p)
    assert r["status"] == r_oris["status"] == 6 and r["algorithm_used"] == 1
    assert not any("newton_kl" in m for m in log), log
    np.testing.assert_array_equal(w, w_oris)


def _many_categories():
    rng = np.random.default_rng(41005)
    G = [rng.integers(0, m, 200).astype(np.int32) for m in (18, 19, 20)]
    return 200, G, [t / t.sum() for t in (rng.exponential(size=m) + .1 for m in (18, 19, 20))]


def _moderate():
    rng = np.random.default_rng(1)
    G = [rng.choice(5, 300, p=[.1, .15, .2, .25, .3]).astype(np.int32) for _ in range(5)]
    return 300, G, [np.array([.32, .26, .2, .14, .08])] * 5


@pytest.mark.parametrize("make,cap,other,ratio", [(_many_categories, 2., 3, .9), (_moderate, 1.5, 11, .995)])
def test_auto_starts_with_oris_on_every_shape(make, cap, other, ratio):
    # GH1-F116: raking (3) and newton_kl (11) alone stop at a higher margin KL here.
    f = make()
    p = dict(inner_max_iter=500, max_weight=cap, min_weight=0.)
    w, r, _ = _raw(f, algorithm=0, **p)
    w_oris, _, _ = _raw(f, algorithm=1, **p)
    w_other, _, _ = _raw(f, algorithm=other, **p)
    assert (r["algorithm_used"], r["status"]) == (1, 6)
    np.testing.assert_array_equal(w, w_oris)
    assert solver_mkl(w, *f[1:]) < ratio * solver_mkl(w_other, *f[1:])


def test_auto_retry_stays_inside_the_allowance():
    f = _keep()
    _, r, _ = _raw(f, algorithm=0, inner_max_iter=8, **_KEEP)
    assert (r["algorithm_used"], r["status"], r["iterations"]) == (11, 4, 8)
