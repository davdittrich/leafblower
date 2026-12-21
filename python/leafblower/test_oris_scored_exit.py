"""GH #1 S2b: ORIS checks score the weights the exit returns
(mirror of tests/testthat/test-oris-scored-exit.R; Python has no best_weights)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd

from leafblower import harvest


def _max_err(w, df, tg):
    W = w.sum()
    return max(abs(w[(df[v] == c).to_numpy()].sum() / W - t)
               for v, cats in tg.items() for c, t in cats.items())


def _run(df, tg, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return harvest(df, tg, attach_weights=False, **kw)


def test_oris_soft_status0_meets_tolerance_on_returned_weights():
    df = pd.DataFrame({"v": ["x", "y", "y", "y"]})
    tg = {"v": {"x": .63, "y": .37}}
    r = _run(df, tg, method="oris_soft", max_weight=2.5, convergence={"absolute": .002})
    ret = _max_err(r["weights"], df, tg)
    # x <= 2.5 of n = 4 caps its share at .625: no capped weights reach .002.
    assert r["result"]["status"] != 0 or ret <= .002, (r["result"]["status"], ret)
    np.testing.assert_allclose(r["result"]["max_error"], ret, rtol=0, atol=1e-11)


def test_unit_unequal_design_weights_reported_equals_returned():
    a = list("pqrppqpqrppppppppqpqqqppppprprpppppppppp")
    b = list("tststststssstttssssssstttttsttttstststss")
    d = np.array([0.196, 2.596, 0.778, 0.616, 1.039, 0.273, 0.476, 1.087, 1.937, 1.331,
                  1.034, 0.682, 1.764, 1.243, 0.199, 0.326, 0.851, 0.089, 0.866, 0.081,
                  0.599, 0.927, 1.016, 2.78, 0.234, 1.926, 1.459, 0.245, 3.173, 0.43,
                  0.576, 1.668, 1.855, 3.653, 0.738, 1.269, 5.316, 2.755, 1.013, 1.42])
    df = pd.DataFrame({"a": a, "b": b})
    tg = {"a": {"p": .3, "q": .3, "r": .4}, "b": {"s": .4, "t": .6}}
    d0 = d.copy()
    d0[[0, 5, 14]] = 0.0  # rows the unit fill holds at min_weight
    for dw, lo in ((d, 0.0), (d0, .2)):
        for m in ("oris_soft", "oris"):
            r = _run(df, tg, method=m, design_weights=dw, max_weight=4, min_weight=lo,
                     bounds_mode="unit", max_iterations=2000,
                     convergence={"metric": "max_err", "absolute": 1e-12})
            np.testing.assert_allclose(r["result"]["max_error"],
                                       _max_err(r["weights"], df, tg),
                                       rtol=0, atol=1e-11, err_msg=f"{m} min_weight {lo}")


def test_solvable_capped_oris_soft_exits_on_criterion():
    key = np.repeat(["ps", "pt", "qs", "qt", "rs", "rt"], [60, 40, 30, 70, 20, 80])
    df = pd.DataFrame({"a": [k[0] for k in key], "b": [k[1] for k in key]})
    tg = {"a": {"p": .45, "q": .30, "r": .25}, "b": {"s": .35, "t": .65}}
    r = _run(df, tg, method="oris_soft", max_weight=1.48, convergence={"absolute": 1e-8},
             max_iterations=2000)
    assert r["result"]["status"] == 0
    assert _max_err(r["weights"], df, tg) <= 1e-8
    assert r["weights"].max() <= 1.48 + 1e-12
