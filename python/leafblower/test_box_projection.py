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
    # oris raises the light row step by step and stops within its default tolerance.
    np.testing.assert_allclose(w, [1.5, .5, 1, 1], rtol=1e-6 if method == "oris" else 1e-10)


_CAP_A = (
    "aaacabcbbaaabababcabcabaaaaabaaaaabbbababbbaabaabbabaaaaaabacaaabaabababaaa"
    "bbabcabaababaaaaabbbbaabbbaacbaaacacbaaaabaabcaaabaaaaaaaabcaaacabbaabaabab"
    "baaaaaaaaaababbaaababbbaabbbbcaabababbcabaacaaababaaaaaaaaabcabcbabccaaaaac"
    "aaaabaaababbaaaaacaaaaaacbcabaaaaacaaabbaabbaaaaaaaaaabaabaaaaaaaaacaabaaac"
    "baaaacabaaaabbaaaacbbaacbcbbabcaabaaaaaccaaabaaaabaabacababaaabaababbaaacaa"
    "aabaaaabcaabbacaacaaabaaabacbcbabaccabbbaaabbaabaaaacbbcaaaabbaacaaabaaacaa"
    "caaaabacbaaaaaacbaabacbaaabaabbabcaaaabaacaaaaaabaabbbacabbabaabbabaabbbaaa"
    "cbbccbaaaaaaaabacbaaacaabbaacbaaabbbaabcbabacaaaabababbacbaaaaacbaabbbbaaaa"
)
_CAP_B = (
    "aacbaaccacacbbbcccbcacbccbcbcaaccaccccbbacacbccababaccbccbbacbcbcbaccbbbabb"
    "cccccbbcbbbcccacbabcbbcacaabbbccbabbccbcccccbcbabcacbccbbbcbccacccbbccccacb"
    "cabcccccacbcacccbbabcacabccbcaabbcacbcccccacbbcbacacabcbcacccccacbaacbcbbaa"
    "ccccbbaabcbcaabaccccccbbcabcacccbccccbccccbbccaacccccbacaaacbabbcccccccbccc"
    "abccccccccbbbccccbbacaacaabcbcbaccbbacaccaccccbbaaccbabcaccccccbcccaababcac"
    "ccbbaccacccbcabccbccbbcccbbcaccbbababcacaaccccacacbbccbbccabccbacccbbccbcca"
    "cbcaacbcbccaacbaccacccbcabbcccccbcbabcaccbccbbcbbabccccbccaccbcbbbcbcbcbcab"
    "accccaccccccbacccacbbccacacbaacccccccbcacacbcabccbcbbccccccaccbccbacbcaabcc"
)


def test_oris_exit_cell_mass_within_cap():
    # Mirror of the R test: the exact exit projection keeps every cell mass <= U_cell.
    df = pd.DataFrame({"a": list(_CAP_A), "b": list(_CAP_B)})
    tg = {"a": {"a": .3, "b": .3, "c": .4}, "b": {"a": .5, "b": .3, "c": .2}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = np.asarray(harvest(df, tg, method="oris", max_weight=2.0,
                               min_weight=0.0, max_iterations=300,
                               attach_weights=False)["weights"])
    g = df.groupby(["a", "b"]).indices
    ratios = [w[ix].sum() / (2.0 * len(ix)) for ix in g.values()]
    assert max(ratios) <= 1 + 1e-10
    np.testing.assert_allclose(w.sum(), 600, rtol=1e-10)
