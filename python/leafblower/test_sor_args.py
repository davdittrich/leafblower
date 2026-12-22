"""GH1-F71 (leafblower-5gyp.71): a given omega runs at that fixed factor in Python as in R.
The R twin is tests/testthat/test-sor-args.R."""

import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

_N = [40, 25, 20, 15]
_DF = pd.DataFrame({"a": np.repeat(["x", "x", "y", "y"], _N),
                    "b": np.repeat(["p", "q", "p", "q"], _N)})
_TG = {"a": {"x": .7, "y": .3}, "b": {"p": .6, "q": .4}}
_R = """
suppressMessages(library(leafblower))
df <- data.frame(a = factor(rep(c("x","x","y","y"), c(40,25,20,15))),
                 b = factor(rep(c("p","q","p","q"), c(40,25,20,15))))
a <- commandArgs(TRUE)
w <- harvest(df, list(a = c(x=.7, y=.3), b = c(p=.6, q=.4)), method = a[1],
             sor = list(omega = as.numeric(a[2])), convergence = list(absolute = 1e-10),
             attach_weights = FALSE)
cat(jsonlite::toJSON(list(w = as.numeric(w), iters = attr(w, "result")$iterations),
                     auto_unbox = TRUE, digits = NA))
"""


def _fit(method, sor):
    out = harvest(_DF, _TG, method=method, sor=sor, convergence={"absolute": 1e-10})
    return out["weights"].to_numpy(), out.attrs["iterations"]


@pytest.mark.parametrize("omega", [0.5, 1.5])
def test_given_omega_is_fixed_and_matches_r(omega):
    method = "raking"
    w, iters = _fit(method, {"omega": omega})
    assert iters != _fit(method, None)[1]
    w_auto, iters_auto = _fit(method, {"omega": omega, "auto": True})
    assert iters_auto == iters and np.array_equal(w_auto, w)
    proc = subprocess.run(["Rscript", "-e", _R, method, str(omega)],
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, proc.stderr
    r = json.loads(proc.stdout)
    assert iters == r["iters"]
    np.testing.assert_allclose(w, r["w"], rtol=0, atol=1e-12)


def test_sor_stops_for_oris():
    # GH1-F78. "auto" is R-only.
    method = "oris"
    for sor in ({"auto": True}, {"omega": 1.5}):
        with pytest.raises(ValueError, match='only "raking" uses it'):
            _fit(method, sor)
    w, iters = _fit(method, False)
    w_none, iters_none = _fit(method, None)
    assert iters == iters_none and np.array_equal(w, w_none)


@pytest.mark.parametrize("key", ["omega_max", "burnin", "omega_mode_id"])
def test_removed_sor_keys_are_unknown(key):
    with pytest.raises(ValueError, match="Unknown sor key"):
        _fit("raking", {key: 1})
