"""GH1-F64 (leafblower-5gyp.66): after its sweeps, oris lowers the margin KL within the caps, and it
stops when it proves that no weights within the caps meet the targets.

Python mirror of tests/testthat/test-oris-refine.R. Fixture S is the same; the random data differ.
"""
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest
from leafblower.test_helpers import solver_kl

_A = {"a1": .3, "a2": .2, "a3": .5}


def _fixture_s(a=_A, miss=False):
    rows = [(f"a{i}", f"b{j}", f"c{k}") for k in (1, 2) for j in (1, 2) for i in (1, 2, 3)]
    d = pd.DataFrame(np.repeat(rows, [10, 40, 1, 10, 1, 20, 2, 10, 40, 5, 2, 40], axis=0),
                     columns=list("abc"))
    if miss:
        rng = np.random.default_rng(4)
        for v in d:
            d.loc[rng.choice(181, 20, replace=False), v] = None
    return d, {"a": a, "b": {"b1": .7, "b2": .3}, "c": {"c1": .3, "c2": .7}}


def _run(d, tg, cap, budget=1000, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(d, tg, method="oris", max_weight=cap, min_weight=0, max_iterations=budget,
                    attach_weights=False, **kw)
    w = np.asarray(r["weights"])
    kl = 0.
    for v, t in tg.items():
        s = pd.Series(w).groupby(d[v].to_numpy()).sum()  # a missing value belongs to no group
        kl += solver_kl(np.array(list(t.values())), np.array([s[c] for c in t]) / s.sum())
    return w, r["result"], kl


def _gap(w, d, tg, cap):
    """Largest fall of the margin KL that its tangent at w allows within the caps."""
    n, s = len(w), np.zeros(len(w))
    for v, t in tg.items():
        g = d[v].to_numpy()
        for c, tc in t.items():
            p = w[g == c].sum() / n
            s[g == c] += (p - tc) / (p + 1e-10)
    o = np.argsort(s)
    y = np.clip(n - cap * np.arange(n), 0, cap)
    return (s @ w - s[o] @ y) / n


@pytest.mark.parametrize("bounds_mode", ["cell", "unit"])
def test_lowest_margin_kl_within_the_caps(bounds_mode):
    d, tg = _fixture_s()
    w, _, kl = _run(d, tg, 2, bounds_mode=bounds_mode)
    assert kl <= 6.5613e-06
    assert _gap(w, d, tg, 2) / kl <= 1e-3
    assert w.max() <= 2


def test_the_proof_ends_the_sweeps_and_is_not_a_fired_rule():
    rng, p = np.random.default_rng(7), 1 / np.arange(1, 6)
    d = pd.DataFrame({f"m{k}": rng.choice(list("12345"), 5000, p=p / p.sum()) for k in range(4)})
    tg = {v: {c: (i + 1) / 15 for i, c in enumerate("12345")} for v in d}
    w, r, kl = _run(d, tg, 1.5, 2000, convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-9})
    assert _gap(w, d, tg, 1.5) / kl <= 1e-3
    assert r["iterations"] < 100
    assert r["status"] == 6
    assert r["convergence_used"]["fired_at_iter"] == -1


def test_lower_margin_kl_with_missing_rows():
    assert _run(*_fixture_s(miss=True), 1.5)[2] <= .0041226  # .0043735 from the sweeps alone


def test_zero_target_rows_stay_empty_without_a_gain():
    d, tg = _fixture_s(a={"a1": .6, "a2": 0., "a3": .4})
    w, _, kl = _run(d, tg, 2)
    assert kl <= .222622
    assert w[(d["a"] == "a2").to_numpy()].sum() < 1e-9


def test_zero_target_rows_get_weight_when_the_targets_cannot_be_met():
    d = pd.DataFrame({"a": np.repeat(["a1", "a2", "a3"], [35, 45, 20]),
                      "b": np.repeat(["b1", "b2", "b1", "b2", "b1", "b2"], [10, 25, 40, 5, 10, 10])})
    w, _, kl = _run(d, {"a": {"a1": .5, "a2": 0., "a3": .5}, "b": {"b1": .9, "b2": .1}}, 2.5)
    assert kl <= .32976  # .36806 with these rows empty
    assert w[(d["a"] == "a2").to_numpy()].sum() > 13
    assert w.max() <= 2.5


def test_weights_exist_when_every_row_has_a_zero_target():
    d = pd.DataFrame({"a": ["a0", "a1"], "b": ["b0", "b1"]})
    w, result, _ = _run(d, {"a": {"a0": 0., "a1": 1.}, "b": {"b0": 1., "b1": 0.}}, 2)
    np.testing.assert_allclose(w, [1., 1.], rtol=1e-12)
    assert result["status"] in (4, 6)
