"""GH1-F52 (leafblower-5gyp.54): oris runs one loop. Its old options and result fields are gone."""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

_R = np.random.default_rng(1)
DF = pd.DataFrame({"a": _R.choice(list("abc"), 500), "b": _R.choice(list("abc"), 500)})
TG = {v: {"a": .33, "b": .33, "c": .34} for v in "ab"}


def _run(method, **kw):
    return harvest(DF, TG, method=method, max_weight=5, attach_weights=False, **kw)


@pytest.mark.parametrize("method", ["oris", "newton_kl"])
def test_result_has_no_field_of_a_removed_option(method):
    assert not {"min_alpha_seen", "final_alpha", "eta_final", "metric_first_check", "metric_prev_check",
                "prev_check_iter", "greedy_sweeps_taken", "homotopy_levels_used",
                "homotopy_final_factor"} & set(_run(method)["result"])


@pytest.mark.parametrize("option", [{"eta_schedule": "tang_dynamic"}, {"eta_start": 5.}, {"eta_end": 1.},
                                    {"eta_schedule_power": 1.}, {"homotopy_levels": 3}, {"homotopy_start_factor": 2.},
                                    {"homotopy_budget_p": 1.}])
def test_a_removed_option_is_an_error(option):
    with pytest.raises(TypeError, match=next(iter(option))):
        _run("oris", **option)


@pytest.mark.parametrize("method", ["oris", "sinkhorn", "greg", "chebyshev", "greenkhorn", "logit", "newton_kl"])
def test_greedy_is_an_option_of_raking_only(method):
    with pytest.raises(ValueError, match="scheduler='greedy' is only supported for method='raking'"):
        _run(method, scheduler="greedy")


def test_raking_takes_greedy():
    assert _run("raking", scheduler="greedy")["result"]["status"] == 0


def test_the_hint_for_adaptive_order_names_raking():
    with pytest.raises(TypeError, match="method='raking', scheduler='greedy'"):
        _run("oris", adaptive_order=True)
