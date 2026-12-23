"""Input checks that R and Python share (tests/testthat/test-input-checks.R)."""
import re
import warnings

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


@pytest.mark.parametrize("text,targets,args", [
    ("the target of variable 'a' does not sum to 1 (within 1e-6): the sum is 100", {"a": {"x": 50, "y": 50}}, {}),
    ("start_weights has length 3, expected 100 (one per row of data)", {}, {"start_weights": [1, 2, 3]}),
    ("the weights sum to n=100, but max_weight=0.5 allows a sum of at most 50", {}, {"max_weight": .5}),
    ("the weights sum to n=100, but min_weight=2 forces a sum of at least 200", {}, {"min_weight": 2.}),
    # The levels q and r become "__other__": the names are those of the solved margins.
    ("variable 'b', level '__other__' has the target 0.01, but all its rows have the design weight 0",
     {"b": {"p": .99, "q": .005, "r": .005}}, {"collapse_vars": "b", "start_weights": [1] * 98 + [0, 0]}),
])
def test_an_input_mistake_stops_with_the_name_of_the_variable_or_the_argument(text, targets, args):
    d = pd.DataFrame({"a": ["x", "y"] * 50, "b": ["p"] * 98 + ["q", "r"]})
    with warnings.catch_warnings(), pytest.raises((ValueError, RuntimeError), match=re.escape(text)):
        warnings.simplefilter("ignore")
        harvest(d, {"a": {"x": .5, "y": .5}, **targets}, **args)
