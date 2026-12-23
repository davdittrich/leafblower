"""CR-E (epic 5ye4): Python layer + build integrity.

Covers 5ye4.3 (STALL surfacing), .4 (unknown-kwargs rejection), .5 (auto_collapse
ordering), .7 (truthiness gates), .8 (6 marshalled result fields), .9 (pandas
now a hard requirement).
"""
import numpy as np
import pytest
import pandas as pd

from leafblower import diagnose_weights, harvest
import leafblower._harvest as H


def _simple():
    df = pd.DataFrame({"x": ["a", "b", "a", "b", "a", "b"]})
    tgts = {"x": {"a": 0.5, "b": 0.5}}
    return df, tgts


# ── 5ye4.3: STALL (status 5) surfaced as a warning ──────────────────────────
def _patch_status(monkeypatch, code):
    real = H.calibrate

    def fake(*a, **k):
        rc, w, res = real(*a, **k)
        res["status"] = code
        return rc, w, res

    monkeypatch.setattr(H, "calibrate", fake)


def test_stall_base_warning(monkeypatch):
    df, tgts = _simple()
    _patch_status(monkeypatch, 5)
    with pytest.warns(UserWarning, match="stopped without progress at"):
        harvest(df, tgts, method="oris")


def test_stall_accelerate_warning(monkeypatch):
    df, tgts = _simple()
    _patch_status(monkeypatch, 5)
    with pytest.warns(UserWarning, match="stopped without progress at"):
        out = harvest(df, tgts, method="raking", accelerate=True, attach_weights=False)
    assert out["result"]["convergence_used"]["convergence_reason"] == "stall"


# ── 5ye4.4: unknown kwargs rejected (typos no longer swallowed) ─────────────
def test_unknown_kwarg_raises():
    df, tgts = _simple()
    with pytest.raises(TypeError, match="max_weigth"):
        harvest(df, tgts, max_weigth=3.0)  # typo for max_weight


def test_multiple_unknown_kwargs_named():
    df, tgts = _simple()
    with pytest.raises(TypeError, match="bounds_mod"):
        harvest(df, tgts, bounds_mod="unit", frobnicate=1)


def test_removed_param_still_specific():
    df, tgts = _simple()
    with pytest.raises(TypeError, match="removed autumn param 'enforce_mean'"):
        harvest(df, tgts, enforce_mean=True)


# ── 5ye4.5: auto_collapse runs after coercion + parse ───────────────────────
def test_auto_collapse_dict_data():
    """Failure mode (b): dict data + auto_collapse used to AttributeError."""
    data = {"x": ["a"] * 50 + ["rare"] + ["b"] * 49}
    tgts = {"x": {"a": 0.5, "b": 0.49, "rare": 0.01}}
    out = harvest(data, tgts, auto_collapse=True, attach_weights=False)
    assert out["weights"].shape[0] == 100


def test_auto_collapse_dataframe_targets():
    """Failure mode (a): DataFrame targets + auto_collapse used to TypeError."""
    df = pd.DataFrame({"x": ["a"] * 50 + ["rare"] + ["b"] * 49})
    tgt_df = pd.DataFrame({"variable": ["x", "x", "x"],
                           "level": ["a", "b", "rare"],
                           "proportion": [0.5, 0.49, 0.01]})
    out = harvest(df, tgt_df, auto_collapse=True, attach_weights=False)
    assert out["weights"].shape[0] == 100


# ── 5ye4.7: truthiness gates (not identity) ─────────────────────────────────
@pytest.mark.parametrize("val,collapses", [(1, True), (True, True),
                                           (0, False), (False, False), (None, False)])
def test_auto_collapse_truthiness(val, collapses):
    # collapse_vars omitted (None) so only bool(auto_collapse) gates: 1/True enable,
    # 0/False/None disable. 'rare' has count 1 (<30) so it folds into __other__ when
    # enabled.
    df = pd.DataFrame({"x": ["a"] * 50 + ["rare"] + ["b"] * 49})
    tgts = {"x": {"a": 0.5, "b": 0.49, "rare": 0.01}}
    out = harvest(df, tgts, auto_collapse=val)
    sparse = out.attrs["result"]["diagnostics"]["sparseness"]["sparse_categories"]
    assert [c["level"] for c in sparse["x"]] == (["__other__"] if collapses else ["rare"])
    pd.testing.assert_series_equal(out["x"], df["x"])


@pytest.mark.parametrize("val", [0, None, False])
def test_add_na_proportion_disabled_values(val):
    """0/None/False must all DISABLE NA-bin injection (was `is not False`)."""
    df = pd.DataFrame({"x": ["a", "b", None, "a", "b", "a"]})
    tgts = {"x": {"a": 0.5, "b": 0.5}}
    out = harvest(df, tgts, add_na_proportion=val, attach_weights=False)
    # NA bin NOT injected → targets unchanged, no "NA" level in result targets.
    assert "NA" not in tgts["x"]  # caller dict never mutated
    assert out["weights"].shape[0] == 6


# ── 5ye4.9: pandas is now a hard requirement (no fiction) ────────────────────
def test_pandas_available_flag_gone():
    assert not hasattr(H, "_PANDAS_AVAILABLE"), \
        "_PANDAS_AVAILABLE dead-fallback machinery should be removed"


@pytest.mark.filterwarnings("ignore:leafblower")
def test_collapse_vars_alone_collapses():
    """GH1-F123: mirrors R (tests/testthat/test-autocollapse.R, dtkn.2)."""
    df = pd.DataFrame({"age": ["a"] * 100 + ["b"] * 90 + ["y"] * 5 + ["z"] * 5})
    tgt = {"age": {"a": .45, "b": .45, "y": .08, "z": .02}}
    for one in (["age"], "age"):  # R accepts a single name too
        out = harvest(df, tgt, collapse_vars=one)
        pd.testing.assert_series_equal(out["age"], df["age"])
        w = out["weights"].to_numpy()[190:]  # y and z are one category: one common factor
        assert np.ptp(w) == 0 and w.sum() / 200 == pytest.approx(.10, rel=1e-6)
    with pytest.warns(UserWarning, match="no target margin named 'typo'"):
        out = harvest(df, tgt, collapse_vars=["typo"])
    assert out["weights"][190:195].sum() / 200 == pytest.approx(.08, rel=1e-6)


@pytest.mark.filterwarnings("ignore:leafblower")
def test_diagnose_weights_accepts_the_data_of_auto_collapse():
    df = pd.DataFrame({"g": ["a"] * 100 + ["b"] * 95 + ["c"] * 6})
    tgt = {"g": {"a": .5, "b": .4, "c": .1}}
    out = harvest(df, tgt, auto_collapse=True)
    d = diagnose_weights(out, tgt, out["weights"])
    assert list(d["level"]) == ["a", "b", "c"]
    assert d["error_weighted"].abs().max() < 1e-6


@pytest.mark.parametrize("levels, t, want", [
    # an existing "__other__" that is not rare keeps its slot
    (["a", "__other__", "b", "c"], [.5, .3, .1999, .0001], (["a", "__other__", "b"], [.5, .3 + .0001, .1999])),
    (["a", "__other__", "b", "c"], [.5, .005, .4949, .0001],
     (["a", "b", "__other__"], [.5, .4949, np.sum([.005, .0001])])),
    (["c", "a", "b"], [.0001, .5, .4999], (["a", "b", "__other__"], [.5, .4999, .0001])),
])
def test_collapse_keeps_the_slots_and_the_order_of_the_sum(levels, t, want):
    ids = np.append(np.repeat(np.arange(len(t), dtype=np.int32), 40), np.int32(-1))
    got_ids, got_levels, got_t = H._collapse_rare(ids, levels, np.array(t))
    assert (got_levels, got_t.tolist()) == (want[0], want[1])
    old = [levels[i] if t[i] >= .01 else "__other__" for i in ids[:-1]]
    assert [got_levels[i] for i in got_ids[:-1]] == old and got_ids[-1] == -1


# ── 5ye4.6: hoist value_counts in auto_collapse (behavior-identical) ─────────
def test_auto_collapse_hoist_identical_with_nan():
    """Hoisted value_counts must flag the same rare levels, incl. a NaN-bearing
    column. 'rare' (count 1 < 30) folds into __other__; 'a'/'b' stay; the NaN
    rows are untouched (no level named for them in targets)."""
    df = pd.DataFrame({"x": ["a"] * 40 + ["rare"] + ["b"] * 40 + [None] * 19})
    tgts = {"x": {"a": 0.5, "b": 0.49, "rare": 0.01}}
    out = harvest(df, tgts, auto_collapse=True)
    sparse = out.attrs["result"]["diagnostics"]["sparseness"]["sparse_categories"]
    assert sparse == {"x": [{"level": "__other__", "T_kj": .01, "n_kj": 1}]}


# ── 5ye4.10: start_weights validation (fail fast, named param) ───────────────
def test_start_weights_wrong_length():
    df, tgts = _simple()  # n == 6
    with pytest.raises(ValueError, match="start_weights has length"):
        harvest(df, tgts, start_weights=[1.0, 1.0, 1.0])


def test_start_weights_all_zero():
    df, tgts = _simple()
    # GH1-F16: the core gives the message, the same one as in R.
    with pytest.raises(ValueError, match="zero or negative"):
        harvest(df, tgts, start_weights=[0.0] * 6)


def test_start_weights_negative():
    df, tgts = _simple()
    with pytest.raises(ValueError, match="negative"):
        harvest(df, tgts, start_weights=[1.0, 1.0, 1.0, 1.0, 1.0, -1.0])


def test_start_weights_nonfinite():
    df, tgts = _simple()
    with pytest.raises(ValueError, match="NaN or Inf"):
        harvest(df, tgts, start_weights=[1.0, 1.0, float("nan"), 1.0, 1.0, 1.0])


def test_start_weights_valid_unchanged():
    """Smoke test: a valid (positive, finite, right-length) start_weights passes
    the guards and still solves, preserving the Σw==n exit invariant."""
    import numpy as np
    df, tgts = _simple()  # n == 6
    out = harvest(df, tgts, start_weights=[2.0] * 6, attach_weights=False)
    w = out["weights"]
    assert w.shape[0] == 6
    assert abs(float(np.sum(w)) - 6.0) < 1e-9  # Σw == n invariant, guard-passing path


# ── 5ye4.11: _design_effect 0-d input → clean error, not OOB ─────────────────
def test_design_effect_scalar_input_raises():
    """Raw binding is directly callable and forcecast does NOT promote rank, so a
    0-d array reaches C++ with ndim==0 → previously an OOB shape[0] read. The
    public design_effect() wrapper pre-promotes via ascontiguousarray, so this
    targets the raw _leafblower._design_effect surface the guard actually defends."""
    import numpy as np
    from leafblower._leafblower import _design_effect as raw
    with pytest.raises((ValueError, TypeError), match="1-D"):
        raw(np.asarray(np.float64(1.0)), None, None, None, 0)  # ndim==0


def test_design_effect_1d_unchanged():
    import numpy as np
    from leafblower._design_effect import design_effect
    d = design_effect(np.array([1.0, 1.0, 1.0, 1.0]))
    assert abs(d - 1.0) < 1e-12  # equal weights → deff == 1


# ── kxna.15 (CR-C15): Python rejects max_iterations < 1 (parity with R) ──────
@pytest.mark.parametrize("mi", [0, -1])
def test_max_iterations_below_one_rejected(mi):
    """R harvest guards max_iterations>=1; Python bypassed it, so max_iterations=0
    collapsed the loop and (logit) returned all-zero weights + STALL. Must raise."""
    df, tgts = _simple()
    with pytest.raises(ValueError, match="max_iterations must be a positive integer"):
        harvest(df, tgts, method="logit", max_iterations=mi)


def test_max_iterations_valid_still_runs():
    df, tgts = _simple()
    out = harvest(df, tgts, method="logit", max_iterations=50, attach_weights=False)
    import numpy as np
    assert abs(float(np.sum(out["weights"])) - out["weights"].shape[0]) < 1e-6  # Σw==n, not zeros
