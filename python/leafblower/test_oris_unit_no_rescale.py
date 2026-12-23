"""GH #1 N1: ORIS in bounds_mode="unit" bounds the cell masses at total n
before the water-fill and applies no rescale after it
(mirror of tests/testthat/test-oris-unit-no-rescale.R)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd

from leafblower import harvest


def test_unit_no_room_other_cell_takes_the_rest():
    df = pd.DataFrame({"x": ["a", "a", "b", "b"]})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(df, {"x": {"a": .25, "b": .75}}, method="oris",
                    design_weights=np.array([2.55, .05, 1.35, .05]),
                    min_weight=.3, max_weight=1.1, bounds_mode="unit",
                    max_iterations=10, attach_weights=False)
    # Same hand derivation as the R test: cell b takes its cap 2.2 (both units at 1.1),
    # cell a is the exact KL fill (1.1, .7) of the rest 1.8.
    np.testing.assert_allclose(r["weights"], [1.1, .7, 1.1, 1.1], rtol=1e-10)
    np.testing.assert_allclose(r["weights"].sum(), 4.0, rtol=1e-12)
    assert r["result"]["status"] == 6  # the caps rule the targets out


def test_unit_with_room_sum_n_and_bounds():
    rng = np.random.RandomState(404)
    n = 500
    d = np.concatenate([rng.uniform(.5, 1.5, n - 5), rng.exponential(5, 5)])
    df = pd.DataFrame({"a": rng.choice(list("abc"), n, p=[.5, .3, .2]),
                       "b": rng.choice(list("abc"), n, p=[.3, .4, .3])})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(df, {"a": {"a": .4, "b": .35, "c": .25},
                         "b": {"a": .33, "b": .33, "c": .34}},
                    method="oris", design_weights=d, min_weight=.3, max_weight=3,
                    bounds_mode="unit", max_iterations=500,
                    convergence={"metric": "max_err", "absolute": 1e-5}, attach_weights=False)
    w = r["weights"]
    assert abs(w.sum() - n) < 1e-10 * n
    assert w.min() >= .3 - 1e-12 and w.max() <= 3 + 1e-12
