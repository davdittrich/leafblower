"""GH1-N2, GH1-F82: mirror of the first test of tests/testthat/test-greenkhorn-capped.R."""

import numpy as np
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
