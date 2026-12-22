"""GH1-F16 (leafblower-9lj1): results do not depend on the scale of the design weights.
Owner of the rule: lbw::normalize_to_sum_n (src/lbw_math.hpp), called at the head of
dispatch_solver; design_effect_compute takes relative weights and the aggregator scales each sum itself."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest

from leafblower import diagnose_weights, harvest
from leafblower._leafblower import _design_effect, calibrate

TINY = 2.0 ** -1074
BIG = np.finfo(float).max
ALG = {"auto": 0, "oris": 1, "raking": 3, "sinkhorn": 4, "chebyshev": 5, "greg": 6,
       "oris_soft": 8, "greenkhorn": 9, "logit": 10, "newton_kl": 11}

_rng = np.random.default_rng(1)
N = 300
GID = [_rng.integers(0, 3, N).astype(np.int32), _rng.integers(0, 4, N).astype(np.int32)]
DN = _rng.uniform(0.5, 2, N)
TGT = [np.array([0.5, 0.3, 0.2]), np.array([0.1, 0.2, 0.3, 0.4])]


def _solve(method, d, cap, gid=GID, cats=(3, 4), tgt=TGT):
    d = np.asarray(d, dtype=float)
    status, w, res = calibrate(
        len(d), len(gid), d, gid, list(cats), tgt,
        {"algorithm": ALG[method], "min_weight": 0.0, "max_weight": cap}, None)
    return status, w, res["message"]


# ── Solves: d and c*d give one result ────────────────────────────────────────
# Cap 2 is infeasible for some methods: only a power-of-two c is exact there.
@pytest.mark.parametrize("d,c,cap", [
    pytest.param(np.ones(N), 2.0, 2.0, id="P1"),
    pytest.param(DN, 4.0, 5.0, id="P2"),
    pytest.param(DN, 0.125, 2.0, id="P3"),
])
@pytest.mark.parametrize("method", ALG)
def test_scale_free(method, d, c, cap):
    s1, w1, _ = _solve(method, d, cap)
    s2, w2, _ = _solve(method, c * d, cap)
    assert s1 == s2
    assert w1.tobytes() == w2.tobytes()


@pytest.mark.parametrize("c", [1e-18, 1e-310, 1e300, 2.0 ** -1000, 2.0 ** 1000])
@pytest.mark.parametrize("method", ALG)
def test_extreme_scale(method, c):
    s1, w1, _ = _solve(method, DN, 5.0)
    s2, w2, msg = _solve(method, c * DN, 5.0)
    assert s1 == s2, msg
    if np.frexp(c)[0] == 0.5:
        assert w1.tobytes() == w2.tobytes()
    else:
        np.testing.assert_allclose(w2, w1, rtol=1e-12, atol=0)


@pytest.mark.parametrize("v", [BIG, TINY])
def test_validator_accepts_any_positive_total(v):
    status, w, msg = _solve("raking", [v] * 4, 5.0,
                            [np.array([0, 1, 0, 1], dtype=np.int32)], (2,), [np.array([.5, .5])])
    assert status == 0, msg
    np.testing.assert_allclose(w, np.ones(4), rtol=1e-15, atol=0)


def test_validator_rejects_all_zero():
    status, _, msg = _solve("raking", [0.0] * 4, 5.0,
                            [np.array([0, 1, 0, 1], dtype=np.int32)], (2,), [np.array([.5, .5])])
    assert status == 3
    assert "total weight is zero or negative" in msg


# ── Kernel, read through newton_kl on one single-category margin ─────────────
def _kernel(d):
    d = np.asarray(d, dtype=float)
    status, w, msg = _solve("newton_kl", d, 1e3, [np.zeros(len(d), dtype=np.int32)],
                            (1,), [np.array([1.0])])
    assert status == 0, msg
    return w


def _near(w, want):  # the solver's exit scales once more to sum n
    np.testing.assert_allclose(w, want, rtol=4 * 2.0 ** -53, atol=0)


def test_kernel_keeps_positive_rows_positive():
    d = np.array([TINY, 7.8, 0.1, 0.1])
    w = _kernel(d)
    assert w[0] > 0.0
    _near(w[1:], d[1:] * 0.5)
    assert _kernel([TINY, 1.95, 0.025, 0.025])[0] == 2 * TINY
    assert _kernel([2.1, TINY])[1] == TINY


def test_kernel_keeps_zero_rows_zero():
    assert _kernel([0.0, 3.0, 5.0])[0] == 0.0


def test_kernel_range_ends():
    _near(_kernel([BIG, BIG]), [1.0, 1.0])
    assert _kernel([TINY, TINY]).tolist() == [1.0, 1.0]


def test_kernel_row_contract():
    w = _kernel([1.0, 5.0])
    for got, d in zip(w, (1, 5)):
        exact = Fraction(2 * d, 6)
        assert abs(Fraction(float(got)) - exact) <= exact * Fraction(4, 2 ** 53)


def test_kernel_leaves_the_n_scale_alone():
    d = np.array([1 + 10 * 2.0 ** -52, 1.0, 1.0, 1.0])  # sum = n(1 + 5u)
    for c in (1.0, 2.0, 2.0 ** -700, 2.0 ** 900):
        _near(_kernel(c * d), d)


# ── Public harvest ───────────────────────────────────────────────────────────
@pytest.mark.parametrize("v,exact", [(TINY, True), (1e-18, False), (BIG, False)])
def test_harvest_scale_free(v, exact):
    df = pd.DataFrame({"a": ["x", "y", "y", "x", "x"] * 20})
    tg = {"a": {"x": 0.5, "y": 0.5}}

    def run(sw):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return harvest(df, tg, method="raking", start_weights=sw,
                           attach_weights=False)["weights"]

    w1, w2 = run(np.ones(100)), run(np.full(100, v))
    if exact:
        assert w1.tobytes() == w2.tobytes()
    else:
        np.testing.assert_allclose(w2, w1, rtol=1e-12, atol=0)


# ── design_effect ────────────────────────────────────────────────────────────
def _deff(w, y=None, codes=None, cats=None):
    if y is None:
        return _design_effect(np.asarray(w, dtype=float), None, None, None, 0)
    codes = np.asarray(codes, dtype=np.int32)
    return _design_effect(np.asarray(w, dtype=float), np.asarray(y, dtype=float),
                          codes.ravel(), np.asarray(cats, dtype=np.int32), len(cats))


@pytest.mark.parametrize("c", [1e-310, 1e-15, 1e300, 2.0 ** -1000])
def test_design_effect_scale_free(c):
    rng = np.random.default_rng(3)
    w = rng.uniform(.5, 2, N)
    codes = np.column_stack([rng.integers(0, 3, N), rng.integers(0, 4, N)])
    y = rng.normal(size=N)
    a, b = _deff(w, y, codes, (3, 4)), _deff(c * w, y, codes, (3, 4))
    for key in ("deff_K", "deff_H"):
        if np.frexp(c)[0] == 0.5:
            assert a[key] == b[key]
        else:
            np.testing.assert_allclose(b[key], a[key], rtol=1e-12, atol=0)


@pytest.mark.parametrize("v", [BIG, TINY])
def test_kish_range_ends(v):
    assert _deff([v, v])["deff_K"] == 1.0


def test_design_effect_zero_weight_row():
    """A row without weight does not reach deff_H, whatever its outcome."""
    a = [[0], [0], [1]]
    big = _deff([0, 1.5, 1.5], [BIG, 1, 2], a, (2,))["deff_H"]
    assert big == _deff([0, 1.5, 1.5], [0, 1, 2], a, (2,))["deff_H"]


def test_design_effect_tiny_weight_row():
    """A tiny weight with a large outcome keeps its share: var_u / var_y = 1 / 1.75."""
    r = _deff([TINY, 1.5, 1.5], [2.0 ** 537, 1, 2], [[0], [0], [1]], (2,))
    assert r["deff_K"] == 1.5
    assert abs(r["deff_H"] - float(Fraction(6, 7))) <= 1e-12


# ── diagnose_weights ─────────────────────────────────────────────────────────
def _shares(x, w, target):
    return diagnose_weights(pd.DataFrame({"a": x}), {"a": target}, w)["prop_weighted"].tolist()


def test_diagnose_weights_scale_free():
    x, tg = ["x", "y", "y", "x"] * 5, {"x": 0.5, "y": 0.5}
    assert _shares(x, np.full(20, BIG), tg) == [0.5, 0.5]
    w = np.random.default_rng(2).uniform(.5, 2, 20)
    assert _shares(x, w * 2.0 ** 1020, tg) == _shares(x, w, tg)


def test_diagnose_weights_small_shares():
    """Each sum keeps its own scale: no share is flushed by another row's size."""
    tg = {"x": 0.5, "y": 0.5}
    assert _shares([None, "x"], [BIG, TINY], {"x": 1.0}) == [1.0]
    assert _shares(["x", "y"], [2.0, 2 * TINY], tg)[1] == TINY
    assert _shares(["x", "y"], [1.5, TINY], tg)[1] == TINY
    assert _shares(["x", "y", "y"], [BIG, 2.0 ** -51, 2.0 ** -51], tg)[1] == TINY
