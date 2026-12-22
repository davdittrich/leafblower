"""GH1-F7: greg ends at the optimum. Mirror of tests/testthat/test-greg-optimum.R."""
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
