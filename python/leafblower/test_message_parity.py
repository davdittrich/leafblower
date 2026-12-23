"""One owner of the result text (rk_calibrate): R and Python give the same status and the same text."""
import json
import re
import subprocess
import warnings

import numpy as np
import pytest

from leafblower import harvest
from leafblower.test_helpers import METHODS, capped, unmet_p, unmet_r20

R_CODE = r"""
suppressMessages(library(leafblower))
x <- jsonlite::fromJSON(readLines(commandArgs(TRUE)[1]), simplifyDataFrame = FALSE)
run <- function(case) {
  p <- x$data[[case$data]]
  warned <- character()
  out <- tryCatch(withCallingHandlers({
    r <- attr(harvest(as.data.frame(p$df), lapply(p$tg, unlist), method = case$method, max_iterations = case$budget,
                      max_weight = case$cap, convergence = case$convergence, attach_weights = FALSE), "result")
    list(r$status, r$message)
  }, warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") }),
  leafblower_infeasible = function(e) list(2L, conditionMessage(e)),
  error = function(e) list(3L, conditionMessage(e)))
  c(out, list(as.list(warned)))
}
cat("\nJSON", jsonlite::toJSON(lapply(x$cases, run), auto_unbox = TRUE), "\n", sep = "")
"""


def _python(problem, case):
    df, tg = problem
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            r = harvest(df, tg, method=case["method"], max_iterations=case["budget"], max_weight=case["cap"],
                        convergence=case["convergence"], attach_weights=False)["result"]
            out = [r["status"], r["message"]]
        except RuntimeError as e:
            out = [2, str(e)]
        except ValueError as e:
            out = [3, str(e)]
    return out + [[str(w.message) for w in caught]]


def _mask(result):
    """The compilers of R and Python use different -O levels. So the digits of an error below 1e-12 differ, and a tie
    in the last digit decides which iteration is the best one."""
    text = json.dumps([result[0], result[1], [w for w in result[2] if "sparse" not in w]])
    text = re.sub(r"best at iteration \d+", "best at iteration ~", text)
    return re.sub(r"\d\.\d\de-(1[2-9]|[2-9]\d|\d{3})|0\.00e\+00", "~0", text)


def test_status_and_text_are_the_same_in_r_and_python(current_r_package, tmp_path):
    empty = unmet_p()[1]
    empty["a"].update({"q": .3, "none": .1})  # a target above 0 for a level without rows
    data = {"solvable": capped(2.)[0][:2], "unmet": unmet_r20()[:2], "empty": (unmet_p()[0], empty)}
    rule = {"metric": "max_err", "absolute": 1e-9}
    cases = [dict(data=d, method=m, budget=b, cap=c, convergence=rule)
             for d, c in (("solvable", 5.), ("unmet", 1.5)) for m in [*METHODS, "auto"] for b in (1, 2, 500)]
    cases += [dict(data="empty", method=m, budget=50, cap=5., convergence=rule) for m in METHODS]
    cases += [dict(data="solvable", method="oris", budget=50, cap=.5, convergence=rule),
              dict(data="solvable", method="oris", budget=50, cap=5., convergence={"absolute": -1.})]
    path = tmp_path / "in.json"
    path.write_text(json.dumps({"cases": cases, "data": {
        k: {"df": {v: df[v].astype(str).tolist() for v in df}, "tg": tg} for k, (df, tg) in data.items()}}))
    out = subprocess.run(["Rscript", "-e", R_CODE, str(path)], capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    in_r = json.loads(out.stdout.rpartition("\nJSON")[2])
    in_python = [_python(data[c["data"]], c) for c in cases]
    assert [_mask(r) for r in in_r] == [_mask(p) for p in in_python]
    assert {r[0] for r in in_python} == {0, 2, 3, 4, 5, 6}  # no input is known that gives status 1
    for status, text, warned in in_python:
        warned = [w for w in warned if "budget" in w or "progress" in w or "reached" in w]
        assert warned == ([f"leafblower: {text}"] if status in (4, 5, 6) else [])


def test_a_tolerance_that_is_negative_or_not_finite_is_an_error():
    df, tg = unmet_r20()[:2]
    for bad in (-1., np.nan, np.inf):
        for c in ({"absolute": bad}, {"improvement": bad}, {"tol": bad, "rule": "threshold"}, {"tol": bad}):
            with pytest.raises(ValueError, match="convergence tolerances must be finite and >= 0"):
                harvest(df, tg, convergence=c)


@pytest.mark.parametrize("bad", [-1., np.nan, np.inf])
def test_a_ridge_lambda_that_is_negative_or_not_finite_is_an_error(bad):
    df, tg = unmet_r20()[:2]
    with pytest.raises(ValueError, match="ridge_lambda must be finite and >= 0"):
        harvest(df, tg, method="newton_kl", ridge_lambda=bad)


def test_the_result_uses_names_and_holds_each_field_once():
    df, tg = unmet_r20()[:2]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(df, tg, method="auto", max_iterations=2, max_weight=1.5, attach_weights=False)["result"]
    assert r["algorithm_used"] in ("oris", "newton_kl")
    assert list(r["convergence_used"]) == ["metric", "rule", "tol", "fired_at_iter", "solver_objective", "convergence_reason"]
    assert not [k for k in r if k.startswith("convergence_") and k != "convergence_used"]
