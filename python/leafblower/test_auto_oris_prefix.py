"""GH1-F3 (leafblower-s36o): the AUTO route to ORIS keeps its "[AUTO->ORIS] " log prefix.

AUTO is reachable only through a direct rk_calibrate caller (harvest() rejects
method="auto"; the R bridge routes itself), so this drives the raw binding with
algorithm=0 (RK_ALG_AUTO). A compressed table (M_cell << n) routes to ORIS, and
oris_solve prefixes its entry message when c_api.cpp flags the AUTO selection.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd

from leafblower._leafblower import calibrate

RK_ALG_AUTO = 0
RK_ALG_ORIS = 1


def _run(algorithm):
    rng = np.random.RandomState(5)
    n = 400
    levels = {"a": ["x", "y"], "b": ["p", "q"], "c": ["m", "o"]}
    targets = {"a": [0.5, 0.5], "b": [0.5, 0.5], "c": [0.5, 0.5]}
    group_ids, cat_counts, targets_list = [], [], []
    for col, lv in levels.items():
        code = pd.Categorical(rng.choice(lv, n), categories=lv).codes.astype(np.int32)
        group_ids.append(np.ascontiguousarray(code))
        cat_counts.append(len(lv))
        targets_list.append(np.asarray(targets[col], dtype=np.float64))
    params = {"algorithm": algorithm, "verbose": 1, "max_weight": 5.0}
    msgs = []
    _status, _w, r = calibrate(
        n, len(levels), np.ones(n), group_ids, cat_counts, targets_list, params,
        msgs.append,
    )
    return r, msgs


def test_auto_route_to_oris_logs_auto_prefix():
    r, msgs = _run(RK_ALG_AUTO)
    assert r["algorithm_used"] == RK_ALG_ORIS, "compressed table must AUTO-route to ORIS"
    assert any(m.startswith("[AUTO->ORIS] ORIS:") for m in msgs), msgs
