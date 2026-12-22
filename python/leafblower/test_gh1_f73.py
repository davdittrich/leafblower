"""GH1-F73 (leafblower-5gyp.73): result has one shape for both values of attach_weights."""

import pandas as pd

from leafblower import harvest


def test_result_keys_do_not_depend_on_attach_weights():
    df = pd.DataFrame({"g": ["a", "a", "a", "b"]})
    target = {"g": {"a": 0.5, "b": 0.5}}
    attached = harvest(df, target, method="raking").attrs["result"]
    detached = harvest(df, target, method="raking", attach_weights=False)["result"]
    assert detached.keys() == attached.keys()
    assert detached["sor"].keys() == attached["sor"].keys()
