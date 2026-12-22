"""GH1-N2, GH1-F82: mirror of the first test of tests/testthat/test-greenkhorn-capped.R."""

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_budget_status_per_solver import _capped


@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
@pytest.mark.parametrize("accelerate", [False, True])
def test_greenkhorn_returns_the_closest_capped_weights(bounds_mode, accelerate):
    (df, target, _), w, cap = _capped(2.)
    out = harvest(df, target, method="greenkhorn", max_weight=cap, min_weight=0.,
                  bounds_mode=bounds_mode, accelerate=accelerate, max_iterations=3000,
                  convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-13},
                  attach_weights=False)
    assert out["result"]["status"] == 0
    assert np.abs(np.asarray(out["weights"]) - w).max() < 1e-4


def test_greenkhorn_does_not_repeat_one_margin_at_a_jump():
    """GH1-F105: mirror of the R test of the same name."""
    m2 = [1, 4, 1, 4, 1, 3, 1, 2, 4, None, 3, None]
    df = pd.DataFrame({"m1": [str(v) for v in (4, 4, 2, 4, 2, 2, 2, 2, 1, 2, 2, 2)],
                       "m2": [None if v is None else str(v) for v in m2],
                       "m3": [str(v) for v in (1, 2, 1, 1, 1, 2, 1, 1, 1, 1, 1, 2)]})
    target = {"m1": {"1": .0189174516017, "2": .9097794257287, "4": .0713031226695},
              "m2": {"1": .2271219007456, "2": .1953010344453, "3": .4996229568300, "4": .0779541079791},
              "m3": {"1": .561048133172, "2": .438951866828}}
    target = {k: {j: v / sum(t.values()) for j, v in t.items()} for k, t in target.items()}
    dw = np.ones(12)
    dw[[0, 3, 10]] = 2.17e-98, 1.42e-32, 5.91e-31
    out = harvest(df, target, method="greenkhorn", max_weight=4., min_weight=0., design_weights=dw,
                  max_iterations=5000, attach_weights=False,
                  convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-10})
    assert out["result"]["status"] == 0
