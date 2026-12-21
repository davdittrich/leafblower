"""GH1-F40 (leafblower-5gyp.42): a negative min_weight is rejected, never used.
Owner: validate_calibrate_inputs (src/validation.cpp), reached by the C API and the R bridge."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower._leafblower import calibrate

RK_BADARG = 3
N = 100
ALGORITHMS = [0, 1, 3, 4, 5, 6, 8, 9, 10, 11]
METHODS = ["raking", "oris", "oris_soft", "sinkhorn", "chebyshev", "greg",
           "greenkhorn", "logit", "newton_kl"]
MSG = "min_weight must be >= 0; got -1"


def _raw(alg, min_weight, bounds_mode):
    gid = [np.tile(np.array([0, 1], dtype=np.int32), N // 2)]
    params = {"algorithm": alg, "min_weight": min_weight, "max_weight": 50.0,
              "bounds_mode": bounds_mode}
    return calibrate(N, 1, np.ones(N), gid, [2], [np.array([0.5, 0.5])], params, None)


@pytest.mark.parametrize("bounds_mode", [0, 1])
@pytest.mark.parametrize("alg", ALGORITHMS)
def test_solve_rejects_negative_min_weight(alg, bounds_mode):
    status, _w, res = _raw(alg, -1.0, bounds_mode)
    assert status == RK_BADARG, (alg, status, res["message"])
    assert MSG in res["message"]


@pytest.mark.parametrize("min_weight", [0.0, -0.0])
def test_solve_accepts_zero_and_negative_zero(min_weight):
    status, _w, _res = _raw(3, min_weight, 0)
    assert status == 0


@pytest.mark.parametrize("bounds_mode", ["unit", "cell"])
@pytest.mark.parametrize("method", METHODS)
def test_harvest_rejects_negative_min_weight(method, bounds_mode):
    df = pd.DataFrame({"a": ["x", "y"] * 10})
    with pytest.raises(ValueError, match=MSG):
        harvest(df, {"a": {"x": 0.5, "y": 0.5}}, method=method, min_weight=-1.0,
                max_weight=5.0, bounds_mode=bounds_mode)
