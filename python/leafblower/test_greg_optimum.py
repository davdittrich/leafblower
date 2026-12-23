"""GH1-F7: greg ends at the optimum. Mirror of tests/testthat/test-greg-optimum.R."""
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest


def _run(df, tg, d=None, cap=5.0, mn=0.0, mode="cell"):
    w = harvest(pd.DataFrame(df), tg, method="greg", design_weights=d, max_weight=cap, min_weight=mn,
                bounds_mode=mode, max_iterations=500, attach_weights=False,
                convergence={"metric": "chi2", "absolute": 1e-18})
    return np.asarray(w["weights"])


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("mode", ["cell", "unit"])
def test_cells_leave_their_bound_again(mode):
    a = np.repeat(["x", "y", "z"], [150, 90, 60])
    b = np.repeat(["s", "t", "s", "t", "s", "t"], [105, 45, 27, 63, 48, 12])
    w = _run({"a": a, "b": b}, {"a": {"x": .6, "y": .4, "z": 0.}, "b": {"s": .5, "t": .5}}, mode=mode)
    np.testing.assert_allclose([w[a == k].sum() / 300 for k in "xyz"], [.6, .4, 0], atol=1e-9)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("light", [1e-1, 1e-3, 1e-5, 1e-8, 1e-12, 1e-300])
def test_category_with_a_small_design_mass(light):
    w = _run({"a": ["l"] + ["h"] * 999}, {"a": {"l": .001, "h": .999}}, d=np.r_[light, np.ones(999)])
    np.testing.assert_allclose(w, 1.0, atol=1e-7)


@pytest.mark.filterwarnings("ignore")
def test_light_cell_moves_to_its_place():
    w = _run({"a": list("xxyy"), "b": list("pqpq")}, {"a": {"x": .475, "y": .525}, "b": {"p": .4751, "q": .5249}},
             d=np.array([1e-6, 3.4 - 1e-6 - 1e-12, 1e-12, .6]), cap=1.9, mn=.9)
    np.testing.assert_allclose(w, [1, .9, .9004, 1.1996], atol=1e-9)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("mode", ["cell", "unit"])
def test_target_of_zero_stays_at_the_floor(mode):
    a = np.repeat(["w", "y", "z"], [5, 5, 10])
    b = np.array(["p", "q"] * 10)
    w = _run({"a": a, "b": b}, {"a": {"w": 0., "y": .4, "z": .6}, "b": {"p": .3, "q": .7}}, mn=.1, mode=mode)
    np.testing.assert_allclose(w[a == "w"], .1, rtol=1e-9)
    s = np.array([w[a == "y"].sum(), w[a == "z"].sum(), w[b == "p"].sum(), w[b == "q"].sum()])
    t = np.array([8., 12., 6., 14.])
    assert ((s - t) ** 2 / t).sum() == pytest.approx(.0125, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
def test_light_category_is_split_in_the_ratio_of_its_design_masses():
    w = _run({"a": list("llhh"), "b": list("pqpq")}, {"a": {"l": .3, "h": .7}, "b": {"p": .5, "q": .5}},
             d=np.array([1e-12, 1e-10, 1., 1.]), cap=np.inf)
    assert w[1] / w[0] == pytest.approx(100, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
def test_target_near_1e_9_next_to_a_very_light_cell():
    # The targets are the shares of w, so w is a solution.
    df = pd.DataFrame({"a": list("bbaaab"), "b": list("ebaceb"), "c": list("bceada")})
    w = np.array([1.3, 1.3e-7, 1.3e-9, 1.4, 1.3, 2])
    tg = {v: {j: w[df[v] == j].sum() / w.sum() for j in sorted(set(df[v]))} for v in df}
    r = harvest(df, tg, method="greg", design_weights=np.array([9.1e-17, .0053, .18, .87, 4.6, .3]), max_weight=2,
                max_iterations=500, attach_weights=False, convergence={"metric": "max_err", "absolute": 1e-9})
    x = np.asarray(r["weights"])
    assert r["result"]["status"] == 0
    assert x.max() <= 2 * (1 + 1e-12) and x.sum() == pytest.approx(6, rel=1e-12)
    assert max(abs(x[df[v] == j].sum() / 6 - t) for v in tg for j, t in tg[v].items()) <= 1e-9


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("mode", ["cell", "unit"])
def test_smallest_reported_chi2_when_a_margin_has_missing_rows(mode):
    n = [4, 2, 4, 6, 1]
    df = pd.DataFrame({"a": np.repeat(np.array(["x", "x", "y", None, None], dtype=object), n),
                       "b": np.repeat(["p", "q", "q", "p", "q"], n)})
    r = harvest(df, {"a": {"x": .05, "y": .95}, "b": {"p": .8, "q": .2}}, method="greg", min_weight=.5, max_weight=2,
                bounds_mode=mode, max_iterations=500, attach_weights=False,
                convergence={"metric": "chi2", "absolute": 1e-18})
    w = np.asarray(r["weights"])
    assert r["result"]["status"] == 5
    assert r["result"]["chi2"] <= 31.36109588 * 1.001  # reference: Nelder-Mead from 200 starts
    assert w.max() <= 2 * (1 + 1e-12) and w.min() >= .5 * (1 - 1e-12)
    assert w.sum() == pytest.approx(17, rel=1e-12)


_UNEVEN = """
import sys, numpy as np, pandas as pd, leafblower
r = np.random.default_rng(int(sys.argv[1]))
n = int(r.integers(4, 30))
df = pd.DataFrame({v: r.integers(0, int(r.integers(2, 5)), n).astype(str) for v in "abc"[: int(r.integers(1, 4))]})
target = {}
for v in df:
    q = r.exponential(size=df[v].nunique()) ** r.integers(1, 12)
    target[v] = dict(zip(sorted(df[v].unique()), q / q.sum()))
d = 10.0 ** r.uniform(-int(r.integers(1, 320)), 0, n)
w = leafblower.harvest(df, target, method="greg", max_weight=2, max_iterations=500, bounds_mode="unit",
                       design_weights=d, attach_weights=False)
assert abs(np.sum(w["weights"]) - n) < 1e-6 * n
"""


@pytest.mark.parametrize("seed", [261, 17530])  # the search for the total, the search for the step
def test_line_search_ends_on_very_uneven_design_weights(seed):
    subprocess.run([sys.executable, "-W", "ignore", "-c", _UNEVEN, str(seed)], check=True, timeout=10)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("mode", ["cell", "unit"])
def test_a_margin_with_missing_rows_is_not_emptied(mode):
    w = _run({"a": ["0", "1", "1", None], "b": ["0", "1", "0", None]},
             {"a": {"0": .9, "1": .1}, "b": {"0": .1, "1": .9}}, d=np.array([.1, 2, 2, 1]), cap=4, mode=mode)
    assert w[:3].sum() > 1
    np.testing.assert_allclose(w[:3] / w[:3].sum(), [.5, .5, 0], atol=1e-2)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("low", [1e-310, 5e-324])
def test_no_numerical_failure_at_a_min_weight_near_the_smallest_double(low):
    df = {"a": ["0", "1", None, None, None, None], "b": list("001111"), "c": list("000111")}
    tg = {"a": {"0": .3, "1": .7}, "b": {"0": 0, "1": 1}, "c": {"0": .5, "1": .5}}
    r = harvest(pd.DataFrame(df), tg, method="greg", min_weight=low, max_weight=2, max_iterations=300,
                attach_weights=False, convergence={"metric": "max_err", "absolute": 1e-6})
    assert r["result"]["status"] == 5
    np.testing.assert_allclose(r["weights"], [low, low, 2, 4 / 3, 4 / 3, 4 / 3], rtol=1e-12)
