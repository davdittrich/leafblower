"""GH1-N1 (leafblower-v0jp): an NA row of margin k is not a category of any
margin (mirror of tests/testthat/test-na-slot-not-a-category.R, tests 1 and 2).

The cell table once stored NA as category cat_counts[k]; the normal-equation
fill (greg, logit, chebyshev) then read it as category 0 of margin k+1, or one
past the end of its buffer when margin k was the last."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

METHODS = ["raking", "greenkhorn", "sinkhorn", "chebyshev", "newton_kl",
           "oris", "oris_soft", "greg", "logit"]
ORDERS = ["first", "middle", "last"]


def _fixture(K):
    """N1a (K = 3, packed cell keys) or N1b (K = 9, general cell keys)."""
    if K == 3:
        rng = np.random.default_rng(3)
        n = 200
        df = pd.DataFrame({"a": rng.choice(["p", "q"], n),
                           "b": rng.choice(["s", "t", "u"], n).astype(object),
                           "c": rng.choice(["x", "y"], n)})
        df.loc[rng.choice(n, 20, replace=False), "b"] = None
        tg = {"a": {"p": .55, "q": .45}, "b": {"s": .3, "t": .3, "u": .4},
              "c": {"x": .5, "y": .5}}
        orders = {"first": ["b", "a", "c"], "middle": ["a", "b", "c"],
                  "last": ["a", "c", "b"]}
    else:
        rng = np.random.default_rng(9)
        n = 400
        v = [f"m{i}" for i in range(1, 10)]
        df = pd.DataFrame({x: rng.choice(["l", "h"], n).astype(object) for x in v})
        df.loc[rng.choice(n, 40, replace=False), "m5"] = None
        tg = {x: {"l": .45, "h": .55} for x in v}
        rest = [x for x in v if x != "m5"]
        orders = {"first": ["m5"] + rest, "middle": v, "last": rest + ["m5"]}
    return df, tg, orders


def _run(df, tg, cols, method):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df[cols], targets={v: tg[v] for v in cols}, method=method,
                       attach_weights=False)["weights"]


def _sums(df, tg, w):
    """Named-category weight sums over every margin, in the fixed order of tg."""
    return np.array([w[(df[v] == j).to_numpy()].sum() for v in tg for j in tg[v]])


@pytest.mark.parametrize("K", [3, 9])
def test_greg_logit_sums_do_not_depend_on_na_margin_position(K):
    df, tg, orders = _fixture(K)
    for m in ["greg", "logit"]:
        gap = np.max(np.abs(_sums(df, tg, _run(df, tg, orders["first"], m))
                            - _sums(df, tg, _run(df, tg, orders["middle"], m))))
        assert gap < 1e-9, f"K={K} {m} first vs middle gap {gap:.3g}"


@pytest.mark.parametrize("order", ORDERS)
@pytest.mark.parametrize("method", METHODS)
def test_every_method_finite_and_sums_to_n(method, order):
    df, tg, orders = _fixture(3)
    w = _run(df, tg, orders[order], method)
    assert np.all(np.isfinite(w))
    np.testing.assert_allclose(w.sum(), len(df), rtol=1e-10)
    if method in ("greg", "logit"):
        ref = _sums(df, tg, _run(df, tg, orders["middle"], method))
        gap = np.max(np.abs(_sums(df, tg, w) - ref))
        assert gap < 1e-9, f"{method} {order} category-sum gap to middle {gap:.3g}"
