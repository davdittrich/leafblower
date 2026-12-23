"""GH #1 F66: one owner of the default metric (default_metric in src/calib_dispatch.hpp). Mirror of
tests/testthat/test-default-metric.R; the raw binding fills rk_params_t with rk_params_init, as a C caller does."""
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._harvest import _METRIC_NAMES
from leafblower._leafblower import calibrate

ALG = {"auto": 0, "oris": 1, "raking": 3, "sinkhorn": 4, "chebyshev": 5, "greg": 6,
       "greenkhorn": 9, "logit": 10, "newton_kl": 11}
WANT = {**dict.fromkeys(ALG, "marginal_kl"), "greg": "chi2", "chebyshev": "max_err", "logit": "max_err"}
DF = pd.DataFrame({"a": ["x", "x", "y", "z"] * 100, "b": ["p", "q", "p", "p", "q"] * 80})
TG = {"a": {"x": .4, "y": .35, "z": .25}, "b": {"p": .5, "q": .5}}


def _raw(method, **params):
    ids = [pd.Categorical(DF[v], categories=list(t)).codes.astype(np.int32) for v, t in TG.items()]
    status, _, r = calibrate(len(DF), 2, np.ones(len(DF)), ids, [3, 2],
                             [np.array(list(t.values())) for t in TG.values()],
                             {"algorithm": ALG[method], **params}, None)
    return status, r


def _metric(method, convergence):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(DF, TG, method=method, convergence=convergence, attach_weights=False)
    return r["result"]["convergence_used"]["metric"]


@pytest.mark.parametrize("method", ALG)
def test_a_core_call_without_a_metric_uses_the_default_of_the_method(method):
    assert _METRIC_NAMES[_raw(method)[1]["convergence_metric"]] == WANT[method]
    assert _METRIC_NAMES[_raw(method, metric=0)[1]["convergence_metric"]] == "max_err"


@pytest.mark.parametrize("conv", [None, {"tol": 1e-3}, {"absolute": 1e-6}, {"improvement": 1e-3}])
@pytest.mark.parametrize("method", [m for m in ALG if m != "auto"])
def test_harvest_without_a_metric_uses_the_default_of_the_method(method, conv):
    assert _metric(method, conv) == WANT[method]


@pytest.mark.parametrize("conv", [{"tol": 1e-3}, {"absolute": 1e-6}, {"improvement": 1e-3}])
def test_a_named_metric_holds(conv):
    assert _metric("oris", {**conv, "metric": "max_err"}) == "max_err"


def test_a_metric_out_of_range_is_an_error():
    for metric in (-2, 7):
        status, r = _raw("oris", metric=metric)
        assert status == 3 and "metric out of range [-1,6]" in r["message"]


@pytest.mark.parametrize("conv", [{"metric": None}, {"metric": None, "pct": 1e-3},
                                  {"metric": None, "absolute": 1e-6}])
def test_metric_none_is_an_error(conv):
    with pytest.raises(ValueError, match="metric must be one of"):
        harvest(DF, TG, method="oris", convergence=conv, attach_weights=False)


@pytest.mark.parametrize("params, want", [({}, "max_err"), ({"metric": 2}, "kl")])
def test_an_early_exit_reports_the_resolved_metric(params, want):
    status, r = _raw("logit", max_weight=float("inf"), **params)
    assert status == 3 and _METRIC_NAMES[r["convergence_metric"]] == want
