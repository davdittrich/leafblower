"""GH1-S1b: a category with a positive target and no positive start mass is infeasible."""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_helpers import METHODS

DF = pd.DataFrame({"x": ["x", "y", "y", "y"]})
TG = {"x": {"x": 0.1, "y": 0.9}}


@pytest.mark.parametrize("method", METHODS)
def test_zero_start_positive_target_raises(method):
    with pytest.raises(RuntimeError, match="^leafblower: infeasible problem: variable 'x', level 'x' has the target 0.1, but all its rows have the design weight 0$"):
        harvest(DF, TG, method=method, min_weight=0.0,
                start_weights=np.array([0.0, 4 / 3, 4 / 3, 4 / 3]),
                attach_weights=False)


@pytest.mark.parametrize("method", METHODS)
def test_positive_start_in_every_category_runs(method):
    harvest(DF, TG, method=method, min_weight=0.0,
            start_weights=np.array([0.1, 4 / 3, 4 / 3, 4 / 3]),
            attach_weights=False)
