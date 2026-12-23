"""GH1-F8 (leafblower-l73k): a target is a share of the weight of the rows with a value in its
margin (mirror of tests/testthat/test-missing-rows.R)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import subprocess
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import diagnose_weights, harvest
from leafblower.test_helpers import METHODS



def _fit(df, tg, method="oris", tol=1e-8, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, tg, method=method, attach_weights=False, max_iterations=5000,
                      convergence={"metric": "max_err", "absolute": tol}, **kw)
    return out["weights"], out["result"]


def _fixture():
    rng = np.random.default_rng(1)
    df = pd.DataFrame({"a": rng.choice(["a1", "a2", "a3"], 400, p=[.5, .3, .2]).astype(object),
                       "b": rng.choice(["b1", "b2"], 400, p=[.6, .4]).astype(object)})
    df.loc[rng.choice(400, 40, replace=False), "a"] = None
    tg = {"a": {"a1": .3, "a2": .3, "a3": .4}, "b": {"b1": .45, "b2": .55}}
    return df, tg, rng.uniform(.5, 2, 400)


@pytest.mark.parametrize("mode", ["cell", "unit"])
@pytest.mark.parametrize("method", METHODS)
def test_missing_rows_keep_a_free_share(method, mode):
    df, tg, dw = _fixture()
    miss = df["a"].isna().to_numpy()
    w, r = _fit(df, tg, method, design_weights=dw, bounds_mode=mode)
    assert r["status"] == 0
    shares = [w[(df[v] == j).to_numpy()].sum() / w[df[v].notna().to_numpy()].sum() - t
              for v in tg for j, t in tg[v].items()]
    assert np.max(np.abs(shares)) <= 1.001e-8
    assert abs(w[miss].sum() / 400 - dw[miss].sum() / dw.sum()) < .05
    w, r = _fit(df, tg, method, design_weights=dw, bounds_mode=mode, add_na_proportion=True)
    assert r["status"] == 0
    np.testing.assert_allclose(w[miss].sum() / 400, dw[miss].sum() / dw.sum(), rtol=1e-6)


def test_a_level_named_na_is_an_ordinary_level():
    df, tg, dw = _fixture()
    idx = np.random.default_rng(4).choice(400, 60, replace=False)
    df.loc[idx[:30], "b"] = "NA"
    df.loc[idx[30:], "b"] = None
    tg["b"] = {"b1": .4, "b2": .5, "NA": .1}
    for pin in (False, True):
        w, r = _fit(df, tg, design_weights=dw, add_na_proportion=pin)
        assert r["status"] == 0
        d = diagnose_weights(df, tg, w)
        assert d["error_weighted"].abs().max() < 1e-7
        assert d.loc[d["level"] == "NA", "prop_original"].item() == 30 / 370
    # auto_collapse merges it like any other rare level, and keeps the missing rows missing.
    tg["b"] = {"b1": .4, "b2": .595, "NA": .005}
    w, _ = _fit(df, tg, auto_collapse=True)
    np.testing.assert_allclose(w[idx[:30]].sum() / np.delete(w, idx[30:]).sum(), .005, rtol=1e-6)


def test_a_missing_value_does_not_become_the_text_nan():
    df = pd.DataFrame({"a": ["x"] * 100 + ["y"] * 100 + ["nan"] * 5 + [np.nan] * 50})
    out = harvest(df, {"a": {"x": .5, "y": .4, "nan": .1}}, auto_collapse=True)
    pd.testing.assert_series_equal(out["a"], df["a"])
    np.testing.assert_allclose(out["weights"][200:205].sum() / out["weights"][:205].sum(), .1, rtol=1e-6)


def test_a_value_without_a_target_is_an_error():
    df, tg, _ = _fixture()
    df.loc[:19, "a"] = "a9"
    msg = r"variable 'a': 20 row\(s\) have a value without a target: 'a9'"
    for d in (df, df.astype("category")):
        for call in (lambda: harvest(d, tg), lambda: harvest(d, tg, auto_collapse=True),
                     lambda: diagnose_weights(d, tg, np.ones(400))):
            with pytest.raises(ValueError, match=msg):
                call()


def test_targets_are_divided_by_their_sum():
    df, tg, dw = _fixture()
    tg["a"]["a1"] = .3000009
    assert _fit(df, tg)[1]["status"] == 0
    d = diagnose_weights(df, tg, dw)
    assert abs(d["target"][:3].sum() - 1) < 1e-15
    miss = df["a"].isna().to_numpy()
    w, r = _fit(df, tg, design_weights=dw, add_na_proportion=True)
    assert r["status"] == 0
    np.testing.assert_allclose(w[miss].sum() / 400, dw[miss].sum() / dw.sum(), rtol=1e-7)
    tg["a"]["a1"] = .30001
    for call in (lambda: harvest(df, tg), lambda: diagnose_weights(df, tg, dw)):
        with pytest.raises(ValueError, match="does not sum to 1"):
            call()


@pytest.mark.usefixtures("current_r_package")
def test_r_python_parity_with_missing_rows(tmp_path):
    df, tg, dw = _fixture()
    idx = np.random.default_rng(4).choice(400, 60, replace=False)
    df.loc[idx[:30], "b"] = "NA"
    df.loc[idx[30:], "b"] = None
    tg["b"] = {"b1": .4, "b2": .5, "NA": .1}
    path = tmp_path / "fx.json"
    path.write_text(json.dumps({"a": df["a"].fillna("").tolist(), "b": df["b"].fillna("").tolist(),
                                "tg": tg, "dw": dw.tolist(), "methods": METHODS}))
    script = f'''f <- jsonlite::fromJSON("{path}"); d <- data.frame(a = f$a, b = f$b); d[d == ""] <- NA
      tg <- lapply(f$tg, unlist)
      fit <- function(m, pin) as.numeric(suppressWarnings(leafblower::harvest(d, tg, method = m, design_weights = f$dw,
        attach_weights = FALSE, max_iterations = 5000, add_na_proportion = pin,
        convergence = list(metric = "max_err", absolute = 1e-8))))
      cat(jsonlite::toJSON(list(free = lapply(f$methods, fit, FALSE), pin = lapply(f$methods, fit, TRUE),
        error = leafblower::diagnose_weights(d, tg, f$dw)$error_weighted), digits = I(17)))'''
    p = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, p.stderr
    r = json.loads(p.stdout)
    for i, m in enumerate(METHODS):
        for key, pin in (("free", False), ("pin", True)):
            np.testing.assert_allclose(_fit(df, tg, m, design_weights=dw, add_na_proportion=pin)[0], r[key][i],
                                       rtol=1e-6, atol=1e-12, err_msg=f"{m} {key}")
    np.testing.assert_allclose(diagnose_weights(df, tg, dw)["error_weighted"], r["error"], rtol=1e-9, atol=1e-14)


@pytest.mark.parametrize("e, cap", [(1e-12, 10), (1e-310, 3)])
def test_logit_meets_the_targets_of_light_rows_next_to_a_heavy_missing_row(e, cap):
    w, r = _fit(pd.DataFrame({"a": ["a", "b", None]}), {"a": {"a": .5, "b": .5}}, "logit", max_weight=cap,
                design_weights=np.array([e, 2 * e, 3.]))
    assert r["status"] == 0
    assert min(w[0], w[1]) > 0
    np.testing.assert_allclose(w[0], w[1], rtol=1e-7)
    assert w.sum() == pytest.approx(3, rel=1e-12)


@pytest.mark.parametrize("dw, light", [((1e-40, 2e-40, 3), 2), ((1e-300, 2e-300, 3), 2), ((1e-100, 1, 1), 1)])
def test_newton_kl_meets_the_targets_next_to_light_rows(dw, light):
    w, r = _fit(pd.DataFrame({"a": ["a", "b", None]}), {"a": {"a": .5, "b": .5}}, "newton_kl", max_weight=10,
                design_weights=np.array(dw, dtype=float))
    assert r["status"] == 0
    assert r["iterations"] <= (10 if light == 2 else 150)
    want = np.sqrt(2) * dw[0] if light == 2 else w[2] * np.sqrt(dw[0])
    np.testing.assert_allclose(w[:2], [want, want], rtol=1e-6)
    assert w.sum() == pytest.approx(3, rel=1e-12)


@pytest.mark.parametrize("missing", [False, True])
@pytest.mark.parametrize("key", [int, str, float])
def test_integer_codes_match_with_and_without_missing_rows(key, missing):
    """pandas stores the codes as floats when a row is missing; the weights are those of text codes."""
    codes = [1] * 60 + [2] * 40 + [None if missing else 1] * 10
    tg = {"g": {"1": .5, "2": .5}}
    want, _ = _fit(pd.DataFrame({"g": [None if c is None else str(c) for c in codes]}), tg)
    # the text "1.0" is not the level 1, as in R
    got, _ = _fit(pd.DataFrame({"g": codes}), {"g": {key(j): t for j, t in tg["g"].items()}})
    np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("column, keys, ids", [
    ([1, True, "1"], ["1", "True"], [0, 1, 0]),            # 1 == True, but the levels differ
    ([9007199254740993, 9007199254740992], [9007199254740993, 9007199254740992], [0, 1]),
    ([1.5, 2.0, None], [2, 1.5], [1, 0, -1]),
    (np.array([1, .5], dtype="float32"), [1, .5], [0, 1]),
    (pd.array([1, None], dtype="Int64"), ["1"], [0, -1]),
    (pd.Categorical([2.0, 1.0, None]), [1, 2], [1, 0, -1]),
    (pd.to_datetime(["2020-01-02", None]), ["2020-01-02"], [0, -1]),
])
def test_values_match_the_text_of_the_level(column, keys, ids):
    from leafblower._harvest import _level_ids
    assert _level_ids(pd.DataFrame({"g": column}), {"g": dict.fromkeys(keys, .5)})["g"].tolist() == ids


@pytest.mark.parametrize("dtype, pool", [
    (object, [1, True, "1", 1.0, 2.5, None, np.nan, pd.NA, pd.NaT, "a", ""]),
    (object, ["a", "b", "", None]), ("str", ["a", "b", "", None]), ("string", ["a", "b", "", None]),
    ("category", ["a", "b", "", None]),
])
def test_shared_objects_give_the_ids_of_unshared_ones(dtype, pool):
    from leafblower._harvest import _distinct_objects, _level_ids, _text
    pick = np.random.default_rng(1).integers(0, len(pool), 400)
    levels = list(dict.fromkeys(_text(x) for x in pool if not pd.isna(x)))[::-1]
    want = [-1 if pd.isna(pool[i]) else levels.index(_text(pool[i])) for i in pick]
    shared = pd.Series([pool[i] for i in pick], index=np.arange(400) % 7, dtype=dtype)
    own = pd.Series(["".join([x, "~"])[:-1] if isinstance(x, str) else x for x in shared], index=shared.index, dtype=dtype)
    wide = pd.DataFrame({"g": shared, "h": shared[::-1].to_numpy()})  # one block: a column can have a stride
    for d in (pd.DataFrame({"g": shared}), pd.DataFrame({"g": own}), wide, wide.iloc[::-1].iloc[::-1]):
        assert _level_ids(d, {"g": dict.fromkeys(levels, 1 / len(levels))})["g"].tolist() == want
    with pytest.raises(ValueError, match=f"{want.count(0)} row.s. have a value without a target: '{levels[0]}'"):
        _level_ids(wide, {"g": dict.fromkeys(levels[1:], 1.)})
    if dtype == object:
        codes, first = _distinct_objects(np.array([1, "x", 2, "y", 3, "x"] * 9, dtype=object)[1::2])
        assert codes.tolist() == [0, 1, 0] * 9 and first.tolist() == [0, 1]
        assert _distinct_objects(np.array([object() for _ in range(9)])) is None


def test_two_keys_with_one_text_are_an_error():
    with pytest.raises(ValueError, match="the target of variable 'g' names a level twice"):
        harvest(pd.DataFrame({"g": [1, 2]}), {"g": {1: .5, "1": .5}})


@pytest.mark.parametrize("metric", ["chi2", "max_err"])
@pytest.mark.parametrize("method", METHODS)
def test_no_method_takes_all_weight_from_the_rows_with_a_value(method, metric):
    def run(columns, targets, **kw):
        d = pd.DataFrame({v: [None if x == "-" else x for x in s] for v, s in zip("abc", columns)})
        tg = {v: {str(j): t for j, t in enumerate(q)} for v, q in zip("abc", targets)}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = harvest(d, tg, method=method, attach_weights=False, max_iterations=300,
                          convergence={"metric": metric, "absolute": 1e-8}, **kw)
        return out["weights"], out["result"]

    w, r = run(["011-", "010-"], [(.9, .1), (.1, .9)], design_weights=np.array([.1, 2, 2, 1]), max_weight=4)
    named = w[:3].sum()
    assert named > 0
    err = max(abs(w[0] / named - .9), abs((w[0] + w[2]) / named - .1))
    np.testing.assert_allclose(r["max_error"], err, rtol=1e-9)
    # The only rows with a value in a belong to a category of b with target 0.
    w, r = run(["01----", "001111", "000111"], [(.3, .7), (0, 1), (.5, .5)], max_weight=2)
    assert w[:2].sum() > 0
    assert np.isfinite(r["best_error"])
