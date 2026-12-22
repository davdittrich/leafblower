"""GH1-F23 (leafblower-5gyp.25): every solver returns the best candidate of the run's selected
metric, and a larger max_iterations never returns a worse one.

Python mirror of tests/testthat/test-best-reached-per-solver.R, through the raw C API. Data come
from numpy's generator, so the numbers differ from the R file; the properties are the same.
"""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_oris_best_reached import _cr_d5, _mkl, _raw, _slack

ALG = {"raking": 3, "sinkhorn": 4, "chebyshev": 5, "greg": 6, "greenkhorn": 9, "logit": 10}
MAX_ERR, L1_WEIGHT, MARGINAL_KL = 0, 5, 6
BUDGETS = [*range(1, 13), 18, 20, 40, 80, 150, 500]


def _score(w, f, metric):
    _, G, T = f
    if metric == MARGINAL_KL:
        return _mkl(w, G, T)
    return max(np.abs(np.bincount(g, w, len(t)) / w.sum() - t).max() for g, t in zip(G, T))


@pytest.mark.parametrize("mode", [0, 1])
@pytest.mark.parametrize("metric", [MARGINAL_KL, MAX_ERR])
@pytest.mark.parametrize("method,accelerate", [
    ("raking", 0), ("raking", 1), ("sinkhorn", 0), ("greenkhorn", 0), ("greenkhorn", 1),
    ("chebyshev", 0), ("greg", 0), ("logit", 0)])
def test_a_larger_budget_is_never_worse(method, accelerate, metric, mode):
    f = _cr_d5()
    eps = _slack(f[0], 3)
    for cap in ([9.0] if method == "logit" else [2.0, 5.0, 9.0]):  # 2 and 5: no capped solution
        best = np.inf
        for B in BUDGETS:
            w, r, _ = _raw(f, algorithm=ALG[method], accelerate=accelerate, metric=metric, rule=0,
                           pct_tol=0.0, absolute_tol=1e-12, max_weight=cap, min_weight=0.0,
                           bounds_mode=mode, inner_max_iter=B)
            v = _score(w, f, metric)
            assert v <= best + eps, (cap, B)
            assert abs(v - r["best_error"]) <= eps, (cap, B)
            best = min(best, v)


@pytest.mark.parametrize("method", ["greg", "chebyshev", "logit", "greenkhorn"])
def test_l1_weight_is_an_error_for_a_method_that_does_not_measure_it(method):
    msg = (f"method '{method}' does not measure .*l1_weight.*pct.*supported metrics: "
           "max_err, mean_err, kl, chi2, grake_norm, marginal_kl")
    f = _cr_d5()
    _, r, _ = _raw(f, algorithm=ALG[method], metric=L1_WEIGHT)
    assert r["status"] == 3
    df = pd.DataFrame({f"m{k}": g.astype(str) for k, g in enumerate(f[1])})
    tg = {f"m{k}": {str(j): float(p) for j, p in enumerate(t)} for k, t in enumerate(f[2])}
    for conv in ({"metric": "l1_weight"}, {"pct": 1e-3}):
        with pytest.raises(ValueError, match=msg):
            harvest(df, tg, method=method, convergence=conv)
