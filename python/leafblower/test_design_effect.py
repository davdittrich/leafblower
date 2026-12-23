"""Surface tests for design_effect Python wrapper."""

import numpy as np
import pandas as pd
import pytest

from leafblower import design_effect, effective_sample_size


def test_design_effect_1arg_matches_kish():
    w = np.array([1.0, 2.0, 3.0, 4.0])
    expected = float(len(w)) * float(np.sum(w**2)) / float(np.sum(w))**2
    assert design_effect(w) == pytest.approx(expected, rel=1e-12)


def test_effective_sample_size():
    w = np.array([1.0, 2.0, 3.0, 4.0])
    assert effective_sample_size(w) == pytest.approx(len(w) / design_effect(w), rel=1e-12)


def test_design_effect_4arg_empty_target_returns_deff_K():
    w = np.array([1.0, 2.0, 3.0, 4.0])
    y = np.array([10.0, 20.0, 30.0, 40.0])
    data = pd.DataFrame({"g": ["a", "b", "a", "b"]})
    d = design_effect(w, outcome=y, data=data, target={})
    assert d == pytest.approx(design_effect(w), rel=1e-12)


def test_design_effect_4arg_r_parity():
    """R-parity: same fixture as test-design.R analytic case -> same deff_H value."""
    np.random.seed(42)
    n = 30
    # 3-level group; X = [1, ind_B, ind_C] (constant column + drop-first, leafblower-xfz4).
    groups = np.repeat(["A", "B", "C"], n // 3)
    w = np.ones(n)
    y = np.where(groups == "A", 10.0, np.where(groups == "B", 20.0, 30.0))
    data = pd.DataFrame({"g": groups})
    target = {"g": {"A": 1/3, "B": 1/3, "C": 1/3}}
    d = design_effect(w, outcome=y, data=data, target=target)
    # Analytic: beta_hat = [10, 10, 20] (intercept=10, B-slope=10, C-slope=20); with the
    # constant in the column space the calibration model reproduces every group mean
    # exactly, so u = [0, 0, 0] (perfect fit) and sigma2_u = 0 -> deff_H = 0.
    assert abs(d) < 1e-12


def test_levels_without_rows_and_one_level_margins():
    """Only the names of the levels count; the values of the target are not read."""
    rng = np.random.default_rng(6)
    n = 60
    df = pd.DataFrame({"a": rng.integers(1, 4, n), "b": rng.choice(["p", "q"], n), "one": "k"})
    w, y = rng.uniform(.5, 2, n), rng.normal(size=n)
    tg = {"a": {1: 1, 2: 1, 3: 1}, "b": {"p": 1, "q": 1}}
    want = design_effect(w, y, df, tg)
    assert design_effect(w, y, df, {"a": {0: 1, 1: 1, 9: 1, 2: 1, 3: 1}, "b": tg["b"]}) == want
    many = {"a": {**tg["a"], **{f"e{i}": 0 for i in range(50000)}}, "b": tg["b"]}  # level x level: 10 GB
    assert design_effect(w, y, df, many) == want
    assert design_effect(w, y, df, {**tg, "one": {"k": 1}}) == pytest.approx(want, rel=1e-12)
    # integer codes that pandas stores as floats match integer keys
    assert design_effect(w, y, df.astype({"a": float}), tg) == want


def test_the_binding_rejects_short_vectors():
    from leafblower._leafblower import _design_effect as raw
    w, ids = np.ones(4), np.array([0, 1, 0, 1], dtype=np.int32)
    for args in ((np.ones(3), [ids], [2]), (np.ones(4), [ids[:3]], [2]), (np.ones(4), [ids], [])):
        with pytest.raises(ValueError, match="length"):
            raw(w, *args)
    with pytest.raises(ValueError, match=r"group_ids\[0\]\[1\]=1 out of range"):
        raw(w, np.ones(4), [ids], [1])
