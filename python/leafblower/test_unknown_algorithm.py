"""GH1-F75: a number that names no method is an error, never a silent AUTO run."""
import numpy as np
import pytest

from leafblower._leafblower import calibrate


@pytest.mark.parametrize("number", [-1, 2, 7, 12])
def test_unknown_algorithm_is_an_error(number):
    g = np.array([0, 0, 0, 1], dtype=np.int32)
    status, _, res = calibrate(4, 1, np.ones(4), [g], [2], [np.array([0.5, 0.5])],
                               {"algorithm": number}, None)
    assert status == 3
    assert f"algorithm {number} names no method" in res["message"]
