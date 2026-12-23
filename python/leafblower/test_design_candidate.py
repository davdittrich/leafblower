"""chi2 and grake_norm count a margin by its shares; no method returns a worse fit than the design weights.

Python mirror of tests/testthat/test-design-candidate.R.
"""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["oris", "raking", "sinkhorn", "greenkhorn", "greg", "logit", "newton_kl", "chebyshev"]


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("metric", ["chi2", "grake_norm"])
@pytest.mark.parametrize("method", METHODS)
def test_status_0_means_that_every_share_fits_also_with_little_non_missing_weight(method, metric):
    d = pd.DataFrame({"a": ["a", "b", None], "x": ["x", "x", "y"]})
    r = harvest(d, {"a": {"a": .3, "b": .7}, "x": {"x": 0, "y": 1}}, method=method, max_weight=3, max_iterations=500,
                attach_weights=False, convergence={"metric": metric, "absolute": 1e-6})["result"]
    if r["status"] == 0:
        assert r["max_error"] < 1e-3
    else:
        assert r["max_error"] > .1


DESIGN = {"max_err": ("max_error", .5), "mean_err": ("mean_error", .25), "kl": ("kl", np.log(2)), "chi2": ("chi2", .5),
          "grake_norm": ("grake_norm", 1.), "marginal_kl": ("margin_kl", np.log(2))}


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("metric", DESIGN)
@pytest.mark.parametrize("method", METHODS)
def test_no_method_fits_worse_than_the_design_weights_but_greg_keeps_a_target_of_0(method, metric):
    d = pd.DataFrame({"a": ["x", "z"], "b": ["t", "s"]})
    r = harvest(d, {"a": {"x": 1, "z": 0}, "b": {"t": .5, "s": .5}}, method=method, max_weight=5, max_iterations=200,
                attach_weights=False, convergence={"metric": metric, "rule": "threshold", "tol": 1e-6})
    field, design = DESIGN[metric]
    if method == "greg":
        assert np.allclose(r["weights"], [2, 0])
    else:
        assert r["result"][field] <= design * (1 + 1e-9)
