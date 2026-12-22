"""GH1-F75: a number that names no method is an error, never a silent AUTO run."""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._leafblower import calibrate


@pytest.mark.parametrize("number", [-1, 2, 7, 8, 12])
def test_unknown_algorithm_is_an_error(number):
    g = np.array([0, 0, 0, 1], dtype=np.int32)
    status, _, res = calibrate(4, 1, np.ones(4), [g], [2], [np.array([0.5, 0.5])],
                               {"algorithm": number}, None)
    assert status == 3
    assert f"algorithm {number} names no method" in res["message"]


def test_removed_oris_soft_and_its_penalties_are_rejected():
    """GH1-F64: method oris_soft and its two penalties are gone, without an alias."""
    df = pd.DataFrame({"g": ["x", "x", "x", "y"]})
    tg = {"g": {"x": .5, "y": .5}}
    with pytest.raises(ValueError, match="method must be one of"):
        harvest(df, tg, method="oris_soft")
    for p in ("capacity_penalty", "alm_penalty"):
        with pytest.raises(TypeError, match=p):
            harvest(df, tg, **{p: .5})
