"""GH1-S1b: a category with a positive target and no positive start mass is infeasible."""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["oris", "oris_soft", "raking", "sinkhorn", "greg",
           "chebyshev", "greenkhorn", "logit", "newton_kl"]
DF = pd.DataFrame({"x": ["x", "y", "y", "y"]})
TG = {"x": {"x": 0.1, "y": 0.9}}


@pytest.mark.parametrize("method", METHODS)
def test_zero_start_positive_target_raises(method):
    with pytest.raises(RuntimeError, match="^leafblower: .*structural zero"):
        harvest(DF, TG, method=method, min_weight=0.0,
                start_weights=np.array([0.0, 4 / 3, 4 / 3, 4 / 3]),
                attach_weights=False)


@pytest.mark.parametrize("method", METHODS)
def test_positive_start_in_every_category_runs(method):
    harvest(DF, TG, method=method, min_weight=0.0,
            start_weights=np.array([0.1, 4 / 3, 4 / 3, 4 / 3]),
            attach_weights=False)
