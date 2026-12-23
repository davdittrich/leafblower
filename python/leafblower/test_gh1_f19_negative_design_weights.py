"""GH1-F19 (leafblower-5gyp.18): a negative design weight is rejected, never used.
Owners: validate_calibrate_inputs (src/validation.cpp), design_effect_compute
(src/design_effect.cpp); standalone aggregator diagnose_weights (Python)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import pytest

from leafblower import design_effect, diagnose_weights, effective_sample_size
from leafblower._leafblower import _design_effect, calibrate

RK_BADARG = 3
N = 100
ALGORITHMS = [0, 1, 3, 4, 5, 6, 9, 10, 11]


def _raw(alg, w):
    gid = [np.tile(np.array([0, 1], dtype=np.int32), N // 2)]
    params = {"algorithm": alg, "min_weight": 0.01, "max_weight": 50.0}
    status, w_out, res = calibrate(
        N, 1, np.asarray(w, dtype=float), gid, [2], [np.array([0.5, 0.5])], params, None)
    return status, w_out, res


def _w(*head):
    return np.array(list(head) + [1.0] * (N - len(head)))


@pytest.mark.parametrize("alg", ALGORITHMS)
@pytest.mark.parametrize("head,idx", [((-0.1,), 0), ((2.1, -5e-324), 1)])
def test_solve_rejects_negative_weight(alg, head, idx):
    status, _w_out, res = _raw(alg, _w(*head))
    assert status == RK_BADARG, (alg, status, res["message"])
    assert f"weights[{idx}]" in res["message"] and "negative" in res["message"]


@pytest.mark.parametrize("head", [(0.0,), (-0.0,)])
def test_solve_accepts_zero_and_negative_zero(head):
    status, _w_out, _res = _raw(3, _w(*head))
    assert status == 0


def test_solve_nan_still_rejected_as_non_finite():
    status, _w_out, res = _raw(3, _w(np.nan))
    assert status == RK_BADARG
    assert "NaN or Inf in initial weights" in res["message"]


@pytest.mark.parametrize("w,idx,txt", [
    ([-1.0, 2.0], 0, "weights[0] = -1 is negative"),
    ([10.0, -5e-324], 1, "weights[1] = -4.94066e-324 is negative"),
])
def test_raw_design_effect_rejects_negative(w, idx, txt):
    with pytest.raises(ValueError, match=txt.replace("[", r"\[").replace("]", r"\]")):
        _design_effect(np.array(w), None, None, None, 0)


@pytest.mark.parametrize("fn", [design_effect, effective_sample_size])
def test_public_design_effect_rejects_negative(fn):
    with pytest.raises(ValueError, match="negative"):
        fn(np.array([-1.0, 2.0]))


@pytest.mark.parametrize("w", [[0.0, 1.0, 1.0], [-0.0, 1.0, 1.0]])
def test_design_effect_accepts_zero(w):
    assert np.isfinite(design_effect(np.array(w)))


def _df():
    return pd.DataFrame({"a": ["x", "y"] * 10}), {"a": {"x": 0.5, "y": 0.5}}


@pytest.mark.parametrize("bad", [-5.0, np.nan, np.inf])
def test_diagnose_weights_rejects_negative_and_non_finite(bad):
    df, tg = _df()
    with pytest.raises(ValueError, match="finite and non-negative"):
        diagnose_weights(df, tg, np.array([bad] + [1.0] * 19))


def test_diagnose_weights_sorted_sums_equal_the_masked_sums():
    from leafblower._harvest import _pow2_share, _pow2_sum
    rng = np.random.default_rng(3)
    g = rng.choice(["a", "b", "c", None], 3000)
    w = 10.0 ** rng.uniform(-300, 300, 3000)
    total = _pow2_sum(w[g != None])  # noqa: E711
    got = diagnose_weights(pd.DataFrame({"g": g}), {"g": {"a": .2, "b": .3, "c": .4, "empty": .1}}, w)
    want = [_pow2_share(_pow2_sum(w[g == lv]), total) for lv in ["a", "b", "c", "empty"]]
    assert got["prop_weighted"].tolist() == want


def test_diagnose_weights_accepts_ones():
    df, tg = _df()
    assert len(diagnose_weights(df, tg, np.ones(20))) > 0
