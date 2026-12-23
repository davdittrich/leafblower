"""chi2 and grake_norm count a margin by its shares.

Python mirror of tests/testthat/test-design-candidate.R.
"""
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
