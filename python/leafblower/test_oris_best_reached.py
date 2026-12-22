"""GH1-T4b (leafblower-5gyp.11): oris and oris_soft return the best fit they reached.

Python mirror of tests/testthat/test-oris-best-reached.R. Data come from numpy's generator, so
the numbers differ from the R file; the properties are the same.
"""
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._leafblower import calibrate


def _kl(T, S):
    """KL of one margin in the solver's form (kl_bin, src/calib_dispatch.hpp), the one Python
    copy: t * (x - log(1 + x)) for T > 0, t = T + 1e-10, x = (S - T) / t; S for T = 0. The
    Taylor series near x = 0 has no cancellation."""
    t = T + 1e-10
    x = (S - T) / t
    h = np.where(np.abs(x) < 1e-3, x**2 * (1/2 - x * (1/3 - x * (1/4 - x / 5))),
                 x - np.log((S + 1e-10) / t))
    return float(np.sum(np.where(T > 0, t * h, S)))


def _mkl(w, G, T):
    """marginal_kl in the solver's form (compute_cell_metrics); every row has a category."""
    return sum(_kl(t, np.bincount(g, w, len(t)) / w.sum()) for g, t in zip(G, T))


def _slack(n, K):
    return 8 * K * (n + 4) * 2.0**-53


def _gen_small(n=20000, R=8, seed=1003, sk=1.5, pz=0.10):
    """Survey-like margins with no capped solution at cap 4 (helper-gh1-fixtures.R)."""
    rng = np.random.default_rng(seed)
    g = np.meshgrid(np.arange(1, R + 1), np.arange(1, 4), np.arange(1, 7), np.arange(1, 3),
                    np.arange(1, 6), indexing="ij")
    reg, wt, age, gen, edu = (a.ravel(order="F") for a in g)
    J = pd.DataFrame({"reg": reg, "wt": wt, "age": age, "gen": gen, "edu": edu}).astype(str)
    pop = np.exp(rng.normal(0, .8, len(J))) * (1 + reg / R)
    k4 = J.reg + "_" + J.wt + "_" + J.age + "_" + J.gen
    u4 = k4.unique()
    pop[k4.isin(rng.choice(u4, round(pz * len(u4)), replace=False)).to_numpy()] = 0
    pop /= pop.sum()
    q = np.exp(rng.normal(0, sk, len(J))) * (pop + .3 / len(J))
    q /= q.sum()
    J["m_rwag"] = k4
    J["m_reg_edu_gen"] = J.reg + "_" + J.edu + "_" + J.gen
    J["m_age_edu"] = J.age + "_" + J.edu
    d = J.iloc[rng.choice(len(J), n, replace=True, p=q)].reset_index(drop=True)
    tg = {}
    for v in J.columns:
        s = pd.Series(pop).groupby(J[v].to_numpy()).sum()
        tg[v] = {c: float(s[c]) for c in sorted(d[v].unique())}
    G = [pd.Categorical(d[v], categories=list(tg[v])).codes for v in tg]
    return d, tg, G, [np.array(list(t.values())) for t in tg.values()]


def _cr_d5():
    rng, n = np.random.default_rng(11), 500
    G = [rng.choice(len(p), n, p=p).astype(np.int32) for p in ([.85, .10, .05], [.75, .25], [.6, .4])]
    return n, G, [np.array([.34, .33, .33]), np.array([.5, .5]), np.array([.5, .5])]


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
def gen_small():
    return _gen_small()


@pytest.mark.parametrize("method", ["oris", "oris_soft"])
@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
@pytest.mark.parametrize("levels", [1, 3])
def test_larger_budget_never_returns_a_worse_fit(gen_small, method, bounds_mode, levels):
    d, tg, G, T = gen_small
    slack, prev = _slack(len(d), len(tg)), np.inf
    for b in (10, 35, 150, 300, 1000, 2000):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = harvest(d, tg, method=method, max_weight=4, min_weight=0, max_iterations=b,
                        bounds_mode=bounds_mode, homotopy_levels=levels, homotopy_start_factor=2.,
                        convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-12},
                        attach_weights=False)
        s = _mkl(r["weights"], G, T)
        assert abs(s - r["result"]["best_error"]) <= slack, b
        assert s <= prev + slack, b
        prev = s


def test_early_stop_above_the_tolerance_is_status_6(gen_small):
    d, tg, _, _ = gen_small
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


def test_auto_keeps_a_better_retry_and_resets_the_oris_fields():
    f = _keep()
    w, r, _ = _raw(f, algorithm=0, inner_max_iter=50, **_KEEP)
    w_oris, r_oris, _ = _raw(f, algorithm=1, inner_max_iter=50, **_KEEP)
    assert r["algorithm_used"] == 11
    assert _mkl(w, *f[1:]) < _mkl(w_oris, *f[1:])
    assert w.max() <= 130
    assert r_oris["homotopy_levels_used"] >= 1
    assert r["homotopy_levels_used"] == 0


def test_auto_retry_stays_inside_the_allowance():
    f = _keep()
    w, r, _ = _raw(f, algorithm=0, inner_max_iter=8, **_KEEP)
    w8, _, _ = _raw(f, algorithm=0, inner_max_iter=8, **_KEEP)
    assert r["iterations"] <= 8
    np.testing.assert_array_equal(w, w8)


@pytest.mark.parametrize("algorithm", [1, 8])
def test_log_overflow_returns_the_best_iterate_with_status_1(monkeypatch, algorithm):
    monkeypatch.setenv("LBW_ORIS_FORCE_PATH", "log")
    f = (4, [np.array([0, 0, 1, 1], np.int32), np.array([0, 1, 0, 1], np.int32)],
         [np.array([.7, .3]), np.array([.4, .6])])
    w, r, log = _raw(f, np.array([1., 2, 3, 4]), algorithm=algorithm, max_weight=float("inf"),
                     min_weight=0., sor_auto=0, sor_omega_fixed=3., metric=0, rule=0,
                     pct_tol=1e-12, inner_max_iter=50, verbose=2)
    assert r["status"] == 1
    assert w.sum() == pytest.approx(4, rel=1e-12)
    assert r["max_error"] < .6
    assert r["message"].startswith("log-factor overflow:")
    assert any("ORIS log-factor overflow in" in m for m in log)


def test_harvest_prints_the_overflow_message(monkeypatch):
    monkeypatch.setenv("LBW_ORIS_FORCE_PATH", "log")
    d = pd.DataFrame({"a": list("xxyy"), "b": list("pqpq")})
    with pytest.warns(UserWarning, match="^leafblower: log-factor overflow:"):
        harvest(d, {"a": {"x": .7, "y": .3}, "b": {"p": .4, "q": .6}}, method="oris",
                start_weights=np.array([1., 2, 3, 4]), max_weight=np.inf, min_weight=0,
                sor={"auto": False, "omega": 3}, max_iterations=50,
                convergence={"metric": "max_err", "rule": "threshold", "tol": 1e-12})
