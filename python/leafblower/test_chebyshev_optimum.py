"""GH1-F21: chebyshev returns the minimax optimum (minima by hand, checked with HiGHS)."""
import numpy as np
import pytest

from leafblower import harvest

I = np.arange(60)
AB = np.repeat(["x", "y", "z"], [150, 90, 60]), np.tile(["s", "t"], 150)
HALF = {"s": 0.5, "t": 0.5}
CASES = {
    "P 4": ((np.where(I % 10 < 6, "p", np.where(I % 10 < 9, "q", "r")), np.where(I % 5 == 0, "t", "s")),
            ({"p": 0.3, "q": 0.4, "r": 0.3}, HALF), 0.5 + (7 * I % 11) / 4, 0.0, 4.0, 0.1),
    "G": ((np.repeat(["1", "2"], 50), np.repeat(["x", "y"], 50)),
          ({"1": 0.5, "2": 0.5}, {"x": 0.8, "y": 0.2}), None, 0.0, 3.0, 0.15),
    "C4": (AB, ({"x": 0.6, "y": 0.4, "z": 0.0}, HALF), None, 0.0, np.inf, 0.0),
    "D2": (AB, ({"x": 0.6, "y": 0.38, "z": 0.02}, HALF), None, 0.1, np.inf, 0.0),
    "C1": ((np.repeat(["x", "z"], 50),), ({"x": 1.0, "z": 0.0},), None, 0.2, np.inf, 0.1),
    # GH1-F39: a cell of small design mass whose optimum needs it at weight 1.1 or more.
    **{f"S5 {d1}": ((np.repeat(["1", "2"], 2), np.tile(["1", "2"], 2)), ({"1": 0.6, "2": 0.4}, {"1": 0.5, "2": 0.5}),
                    np.array([d1, 4 / 3, 4 / 3, 4 / 3]), 0.0, 1.3, 0.0) for d1 in (0.1, 1e-5)},
    # GH1-F49: the design mass of category 2 is s times that of category 1.
    **{f"F0 {s}": ((np.repeat(["1", "2"], 200), np.tile(["1", "2"], 200)), ({"1": 0.5, "2": 0.5},) * 2,
                   np.repeat([1.0, s], 200), 0.0, 5.0, 0.0) for s in (1.0, 1e-18, 1e-20, 1e-300)},
}


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("name", CASES)
def test_chebyshev_returns_the_minimax_optimum(name):
    cols, targets, d, lo, cap, lp = CASES[name]
    data = {f"m{k}": c for k, c in enumerate(cols)}
    r = harvest(data, dict(zip(data, targets)), method="chebyshev", design_weights=d, min_weight=lo,
                max_weight=cap, max_iterations=500, attach_weights=False,
                convergence={"metric": "max_err", "absolute": 1e-9})
    w = np.asarray(r["weights"])
    err = max(abs(w[c == g].sum() / w.sum() - s) for c, t in zip(cols, targets) for g, s in t.items())
    assert err <= lp * (1 + 1e-5) + 1e-9
    assert r["result"]["status"] == (0 if lp == 0 else 5)


@pytest.mark.filterwarnings("ignore")
def test_rounding_at_the_end_is_not_a_failure():
    # GH1-F94: the dual bound proves a max_error of at least 6.9e-5.
    r = harvest({"a": [None, "b", "c", None, None, "b", None, None, "e", "d", "e", "b"]},
                {"a": {"b": .3745, "c": .2505, "d": .1748, "e": .2002}}, method="chebyshev", min_weight=.8,
                max_weight=2, max_iterations=500, attach_weights=False,
                convergence={"metric": "max_err", "absolute": 1e-9})["result"]
    assert r["status"] == 5
    assert r["max_error"] <= 1.12e-4


@pytest.mark.filterwarnings("ignore")
def test_the_reported_max_error_is_minimal_with_missing_rows():
    # GH1-F100: by hand, 3 / (3 + y) - .05 = (y - 1.9) / 17 with y = the weight of the y rows.
    n = [4, 2, 4, 6, 1]
    data = {"a": np.repeat(np.array(["x", "x", "y", None, None], dtype=object), n).tolist(),
            "b": np.repeat(["p", "q", "q", "p", "q"], n).tolist()}
    r = harvest(data, {"a": {"x": .05, "y": .95}, "b": {"p": .8, "q": .2}}, method="chebyshev", min_weight=.5,
                max_weight=2, max_iterations=500, attach_weights=False,
                convergence={"metric": "max_err", "absolute": 1e-9})["result"]
    assert r["status"] == 5
    assert r["max_error"] == pytest.approx((((1.95**2 + 4 * 54.15) ** .5 - 1.95) / 2 - 1.9) / 17, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
def test_short_first_steps_do_not_end_the_run():
    # GH1-F110: the minimum is from HiGHS. A corrector of full size ended the run at .129.
    n, x, u = 600, 60, []
    for _ in range(n * 5 + 40):
        x = 16807 * x % 2147483647
        u.append(x / 2147483647)
    g = np.floor(8 * np.array(u[:n * 5]) ** 1.5).astype(int).reshape(5, n)
    t = 0.02 - np.log(np.array(u[n * 5:])).reshape(5, 8)
    data = {f"m{k}": [str(c) for c in g[k]] for k in range(5)}
    targets = {f"m{k}": {str(j): t[k, j] / t[k].sum() for j in range(8)} for k in range(5)}
    r = harvest(data, targets, method="chebyshev", min_weight=0, max_weight=20, max_iterations=500,
                attach_weights=False, convergence={"metric": "max_err", "absolute": 1e-9})["result"]
    assert r["max_error"] == pytest.approx(0.0322032448, rel=1e-5)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("counts, x, y, err, kl", [
    ((2, 3, 1, 3, 1, 1, 5, 6, 3), (.5, .1, .4), (.6, .3, .1), .24, .25333459),
    ((2, 6, 1, 3, 1, 6, 5, 2, 2), (.1, .2, .7), (.5, .2, .3), .2178571429, .13401882)])
def test_the_margin_kl_is_lowest_at_the_smallest_max_error(counts, x, y, err, kl):
    # GH1-F115: counts are the rows per cell of x by y; err and the lowest KL at it are from clarabel.
    data = {"x": np.repeat(np.tile(["a", "b", "c"], 3), counts), "y": np.repeat(np.repeat(["s", "t", "u"], 3), counts)}
    r = harvest(data, {"x": dict(zip("abc", x)), "y": dict(zip("stu", y))}, method="chebyshev", max_weight=1.5,
                attach_weights=False)["result"]
    assert r["status"] == 5
    assert r["max_error"] <= err * (1 + 1e-6)
    assert r["margin_kl"] <= kl * 1.03
