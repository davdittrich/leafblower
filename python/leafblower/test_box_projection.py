"""GH #1 F1: bounds_mode="unit" returns the exact KL box projection
(mirror of tests/testthat/test-box-projection.R, steps 1 and 3)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

DF = pd.DataFrame({"x": ["A", "A", "B", "B"]})


def _run(method, d, targets, lo, hi):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(DF, {"x": targets}, method=method,
                       design_weights=np.array(d), min_weight=lo,
                       max_weight=hi, bounds_mode="unit",
                       attach_weights=False)["weights"]


@pytest.mark.parametrize("method", ["oris", "raking"])
def test_unit_exact_fill_two_sided(method):
    # Cell A units (10, .1) hold mass 4*10.1/14.1 in [.5, 2]: exact (2, mass - 2).
    w = _run(method, [10, .1, 2, 2], {"A": 10.1 / 14.1, "B": 4 / 14.1}, .5, 2)
    exact = [2, 4 * 10.1 / 14.1 - 2, 4 * 2 / 14.1, 4 * 2 / 14.1]
    np.testing.assert_allclose(w, exact, rtol=1e-10)


@pytest.mark.parametrize("method", ["oris", "raking"])
def test_unit_tiny_next_to_large_no_overflow(method):
    # v = (2, 2e-320): excess / free_sum overflowed to Inf and gave (1.5, 1.5).
    w = _run(method, [1, 1e-320, 1, 1], {"A": .5, "B": .5}, 0, 1.5)
    assert np.all(np.isfinite(w))
    np.testing.assert_allclose(w, [1.5, .5, 1, 1], rtol=1e-10)
