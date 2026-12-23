"""GH #1 F118: the same table as tests/testthat/test-convergence-parser.R. absolute sets only the absolute
tolerance, improvement and pct only the relative one, tol the one that the rule uses."""
import pytest

from leafblower._harvest import _RULES, _parse_convergence


@pytest.mark.parametrize("conv, pct_tol, absolute_tol, rule", [
    ({}, .001, 0, "improvement"),
    ({"absolute": .1}, 0, .1, "threshold"),
    ({"improvement": .01}, .01, 0, "improvement"),
    ({"pct": .02}, .02, 0, "plateau"),
    ({"absolute": .1, "rule": "improvement"}, 0, .1, "improvement"),
    ({"absolute": .1, "rule": "plateau"}, 0, .1, "plateau"),
    ({"improvement": .01, "rule": "threshold"}, .01, 0, "threshold"),
    ({"improvement": .01, "absolute": .1, "rule": "threshold", "stop_when": "any"}, .01, .1, "threshold"),
    ({"pct": .02, "rule": "threshold"}, .02, 0, "threshold"),
    ({"pct": .02, "absolute": .1}, .02, .1, "plateau"),
    ({"rule": "threshold"}, .001, 0, "threshold"),
    ({"tol": .5}, .5, 0, "improvement"),
    ({"tol": .5, "rule": "threshold"}, 0, .5, "threshold"),
    ({"absolute": .1, "tol": .5}, 0, .5, "threshold"),
    ({"absolute": .1, "tol": .5, "rule": "improvement"}, .5, .1, "improvement"),
    ({"improvement": .01, "tol": .5}, .5, 0, "improvement"),
])
def test_each_key_combination_gives_these_tolerances_and_this_rule(conv, pct_tol, absolute_tol, rule):
    got = _parse_convergence(conv)
    assert (got[0], got[1], got[3]) == (pct_tol, absolute_tol, _RULES.index(rule))
