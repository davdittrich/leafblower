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
    assert res["convergence_used"]["objective"] == pytest.approx(want, rel=1e-12)
