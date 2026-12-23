"""Input checks that R and Python share (tests/testthat/test-input-checks.R)."""
import pandas as pd
import pytest

from leafblower import harvest

DF = pd.DataFrame({"a": ["x", "y"] * 50})
TARGET = {"a": {"x": .4, "y": .6}}


@pytest.mark.parametrize("arg", ["attach_weights", "auto_collapse", "add_na_proportion"])
@pytest.mark.parametrize("bad", [1, 0, None, "no"])
def test_a_switch_must_be_true_or_false(arg, bad):
    with pytest.raises(ValueError, match=f"{arg} must be True or False"):
        harvest(DF, TARGET, **{arg: bad})


@pytest.mark.parametrize("bad", [10**10, 2.5, 0, True])
def test_max_iterations_range(bad):
    with pytest.raises(ValueError, match="from 1 to 2147483647"):
        harvest(DF, TARGET, max_iterations=bad)


@pytest.mark.parametrize("arg", ["min_weight", "max_weight", "ridge_lambda"])
def test_a_wrong_type_names_the_parameter(arg):
    with pytest.raises(ValueError, match=f"{arg} has a wrong type or is out of range"):
        harvest(DF, TARGET, **{arg: "a"})


def test_empty_target():
    with pytest.raises(ValueError, match="at least one margin is required"):
        harvest(DF, {})


def test_a_decimal_category_has_15_digits_as_in_r():
    out = harvest(pd.DataFrame({"a": [.1 + .2, 1.0] * 50}), {"a": {"0.3": .4, "1": .6}})
    assert out.attrs["result"]["status"] == 0


@pytest.mark.parametrize("bad", [None, 1, "", ["u", "v"]])
def test_weight_column_must_be_one_name(bad):
    with pytest.raises(ValueError, match="weight_column must be one non-empty string"):
        harvest(DF, TARGET, weight_column=bad)
