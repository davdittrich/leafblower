"""GH1-F87 and GH1-F92: unit mode gives the closest weights under the row caps, and the reported design
distance is that of the returned rows. The R file test-gh1-f87-unit-row-caps.R has the wider tests."""
import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

DW = np.array([0.2, 1.8, 1.0, 1.0, 1.0])


def run(method, mode="unit"):
    d = pd.DataFrame({"a": list("xxxyy"), "b": list("ppqpq")})
    tg = {"a": {"x": 0.7, "y": 0.3}, "b": {"p": 0.6, "q": 0.4}}
    out = harvest(d, tg, method=method, design_weights=DW, min_weight=0.0, max_weight=1.5, bounds_mode=mode,
                  max_iterations=20000, convergence={"metric": "max_err", "absolute": 1e-10})
    return np.asarray(out["weights"]), out.attrs["result"]


@pytest.mark.parametrize("mode", ["unit", "cell"])
@pytest.mark.parametrize("method", ["oris", "sinkhorn", "greenkhorn", "raking", "newton_kl", "greg"])
def test_reported_distance_is_that_of_the_returned_rows(method, mode):
    w, res = run(method, mode)
    want = np.sum((w - DW) ** 2 / DW) if method == "greg" else np.sum(w * np.log(w / DW)) / 5
    assert res["convergence_used"]["solver_objective"] == pytest.approx(want, rel=1e-12)


WANT = {
    "raking": [0.6301993, 1.5, 1.3698007, 0.8698007, 0.6301993],
    "greg": [0.5, 1.5, 1.5, 1.0, 0.5],
    "logit": [0.6814942, 1.4972335, 1.3212723, 0.8212723, 0.6787277],
}


@pytest.mark.parametrize("method", ["oris", "sinkhorn", "greenkhorn", "raking", "newton_kl", "greg", "logit"])
def test_unit_mode_gives_the_closest_weights_under_the_row_caps(method):
    w, res = run(method)
    assert res["status"] == 0
    np.testing.assert_allclose(w, WANT.get(method, [0.5327609, 1.5, 1.4672391, 0.9672391, 0.5327609]), atol=1e-6)


@pytest.mark.parametrize("method", ["oris", "sinkhorn", "greenkhorn", "raking", "newton_kl", "greg", "logit"])
def test_a_row_with_design_weight_0_stays_at_min_weight(method):
    x = 0.29563929272807699
    out = harvest(pd.DataFrame({"a": list("xxyyy")}), {"a": {"x": x, "y": 1 - x}}, method=method,
                  design_weights=np.array([1.0, 0.0, 3.8, 0.2, 0.0]), min_weight=0.25, max_weight=2.5, bounds_mode="unit",
                  convergence={"metric": "max_err", "absolute": 1e-10})
    want = [5 * x - 0.25, 0.25, 2.5, 5 * (1 - x) - 2.75, 0.25]
    assert out.attrs["result"]["status"] == 0
    np.testing.assert_allclose(out["weights"], want, atol=1e-7)
