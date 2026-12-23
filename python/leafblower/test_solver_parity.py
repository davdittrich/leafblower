"""R↔Python parity tests for greg, newton_kl, logit, chebyshev, greenkhorn,
raking, sinkhorn.

Fixture generated from R: set.seed(42); sample(c("x","y","z"), 300, replace=TRUE)
and sample(c("p","q"), 300, replace=TRUE).  Embedded as constants so both sides
run on identical data without filesystem side-effects.

Pattern mirrors test_harvest_na_parity.py:
  1. Build Python result with explicit convergence spec.
  2. Build R result via subprocess Rscript with the SAME explicit convergence spec.
  3. Precheck both converged (max_error < CONV_TOL) before asserting np.allclose.
  4. np.allclose(w_r, w_py, rtol=1e-6, atol=0.0).

Most solver cases pass an explicit convergence spec (rule="improvement",
tol=0.001) on both sides so the stopping point is fixed by the spec, not the
per-method default.  Same spec → same stopping point → byte-identical weights
from the shared C++ core.

The logit, raking, and sinkhorn default-rule cases (test_*_default_rule_parity)
deliberately pass NO explicit rule (convergence=list()/{}) to LOCK the
per-method DEFAULT-rule resolution across bindings.  Both R parse_convergence()
and Python _parse_convergence() resolve an empty convergence to
(rule=improvement, pct_tol=0.001) and no metric; the core (default_metric) picks
max_err for logit.  See leafblower-6uhm.2.  raking and sinkhorn resolve to rule=improvement
too, measured on this fixture; SC2 exists because a per-method default can
diverge between bindings and weight parity on a machine-precision fixture
cannot detect that divergence by itself.

greenkhorn/sinkhorn: sum(w) = n at the exit, as for every solver.
Parity assertion is still valid: both sides call the same C++ core.

greg is a one-shot linear solver (1 iter regardless); max_error ~0.005 is the
chi2-scaled residual, not a non-convergence; _CONV_TOL=0.01 covers it.

Optimization-level asymmetry (phase-02 SC2, leafblower-qzto, distinct from
this file's own SC2 above): the R binary under comparison here builds at
whatever -O level the user's toolchain/Makevars supplies (R sets none of its
own -- CRAN's tools:::.check_make_vars forbids it), while the Python binary
is compiled at -O3 unconditionally (python/CMakeLists.txt:99). This is a
deliberate, bounded, documented decision, not equalized (see CLAUDE.md). The
rtol/atol values in this file are therefore the bound on how much that
asymmetry is allowed to move a result -- a parity failure here is evidence
of a real numerical divergence between the two solver paths, not simply the
compiler flag difference.
"""

import json
import subprocess
import warnings

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

pytestmark = pytest.mark.usefixtures("current_r_package")

# ---------------------------------------------------------------------------
# Shared fixture — generated from R set.seed(42) to guarantee identical data
# ---------------------------------------------------------------------------
_A = [
    "x","x","x","x","y","y","y","x","z","z","x","x","y","y","y","z","z","x","x","z",
    "x","z","x","x","y","z","y","x","y","y","z","z","y","y","y","y","x","x","y","y",
    "z","z","x","x","y","y","y","y","y","z","y","x","y","z","y","y","y","x","x","x",
    "z","x","y","x","x","x","z","z","x","x","y","x","y","y","y","x","y","x","y","z",
    "x","x","z","y","y","z","x","x","y","z","y","x","x","x","x","x","y","z","x","y",
    "x","z","y","x","x","y","x","x","z","y","z","y","y","x","z","x","x","x","z","z",
    "x","y","y","z","y","z","z","y","x","x","y","x","y","z","y","y","y","y","y","z",
    "y","z","y","y","z","y","y","x","x","y","y","x","z","x","y","y","y","y","z","z",
    "y","x","y","x","y","x","x","x","z","y","y","y","x","x","z","y","y","z","z","x",
    "z","y","x","z","z","y","z","x","x","x","y","x","z","y","z","x","x","x","x","x",
    "y","z","z","z","x","x","x","y","z","z","x","z","y","z","y","z","z","x","x","x",
    "z","y","x","z","z","x","x","x","y","x","x","y","z","x","y","y","y","y","z","y",
    "z","y","x","x","z","z","x","y","x","y","x","y","x","z","y","z","y","y","y","z",
    "x","z","x","z","y","x","y","y","y","x","z","y","y","x","z","z","y","z","x","z",
    "z","x","y","y","x","y","z","x","y","z","x","x","y","z","x","y","y","z","z","y",
]
_B = [
    "q","p","p","q","p","p","p","q","p","q","p","q","p","p","q","q","q","p","q","q",
    "q","p","q","p","q","p","p","q","q","p","p","q","p","q","q","q","q","q","p","p",
    "q","p","p","q","q","p","p","q","q","q","q","q","p","p","p","p","q","p","p","q",
    "q","p","p","q","q","p","q","q","p","p","p","q","p","p","q","p","q","q","q","p",
    "p","q","p","q","p","q","q","p","p","q","p","p","q","q","q","q","q","p","q","p",
    "p","p","q","q","q","p","q","p","q","q","p","q","q","p","p","p","q","q","p","q",
    "p","q","p","p","q","q","q","p","p","p","q","p","q","q","p","p","p","q","p","p",
    "p","q","p","p","p","q","q","q","q","p","q","p","p","q","p","p","q","q","p","p",
    "p","q","q","p","q","p","q","p","p","q","p","q","q","p","p","q","p","q","q","q",
    "q","q","p","p","p","q","p","p","q","q","q","p","q","p","p","q","p","p","p","q",
    "p","q","q","p","p","p","q","q","q","p","p","p","p","p","q","q","q","q","q","p",
    "q","q","p","p","q","q","q","q","p","p","q","q","p","p","p","q","p","q","p","p",
    "p","p","q","p","q","q","p","q","q","p","p","p","q","p","q","p","q","p","p","p",
    "q","p","q","q","p","p","q","q","q","p","q","p","q","q","q","p","q","p","p","p",
    "p","q","p","q","q","q","p","q","q","p","q","p","q","p","q","p","p","q","p","p",
]

_TARGETS = {
    "a": {"x": 1/3, "y": 1/3, "z": 1/3},
    "b": {"p": 0.5, "q": 0.5},
}

# Explicit convergence spec applied identically on both sides to ensure
# the same stopping point from the shared C++ core.
_CONV_PY = {"rule": "improvement", "tol": 0.001}
_CONV_R  = 'list(rule="improvement", tol=0.001)'

# Precheck tolerance: max_error must be below this before asserting parity.
# The precheck is an `assert` (see _assert_parity) — a too-tight tol FAILS the
# test LOUDLY, it never silently skips the np.allclose parity assertion.
#
# A single global tol is correct here because every solver's measured fixture
# max_error sits far below 0.01. The binding (largest) case is greg, whose
# ~0.005 is the chi2-scaled one-shot residual, not a convergence failure;
# the entropic/Newton solvers are orders of magnitude tighter. Measured on
# this fixture (R == Python, conv = {rule="improvement", tol=0.001}; greg
# one-shot; logit on default-rule path):
#   greg        max_error = 4.956e-03   (binding case; ~2x headroom under 0.01)
#   newton_kl   max_error = 4.34e-09
#   logit       max_error = 2.22e-16
#   chebyshev   max_error = 1.74e-13
#   greenkhorn  max_error = 0.0         (exact marginal match; NOT > 0.01)
#   raking      max_error = 5.551e-17
#   sinkhorn    max_error = 1.110e-16
# greenkhorn's max_error is the marginal-residual metric (not chi2/KL); it
# converges the marginals exactly on this fixture, so 0.01 has full headroom.
# raking and sinkhorn are the two tightest of every solver in this file;
# greg remains the binding case and 0.01 needs no change.
# If any of these regresses past 0.01 the precheck assert fires loudly,
# surfacing a fixture/convergence regression rather than masking it.
_CONV_TOL = 0.01


def _make_py_df():
    return pd.DataFrame({
        "a": pd.Categorical(_A, categories=["x", "y", "z"]),
        "b": pd.Categorical(_B, categories=["p", "q"]),
    })


_FIXTURE_JSON = json.dumps({"a": _A, "b": _B})

_R_TEMPLATE = (
    'fixture <- jsonlite::fromJSON(\'{fixture_json}\'); '
    'df <- data.frame('
    '  a = factor(fixture$a, levels=c("x","y","z")),'
    '  b = factor(fixture$b, levels=c("p","q")),'
    '  stringsAsFactors=FALSE'
    '); '
    'tgt <- list(a=c(x=1/3,y=1/3,z=1/3), b=c(p=0.5,q=0.5)); '
    'res <- suppressWarnings(leafblower::harvest(df, tgt, method="{method}",'
    '  max_iterations={max_iterations}L, convergence={conv_r})); '
    'ri <- attr(res,"result"); '
    'cat(jsonlite::toJSON(list('
    '  max_error=ri$max_error, status=ri$status, iterations=ri$iterations,'
    '  rule=ri$convergence_used$rule, tol=ri$convergence_used$tol,'
    '  weights=as.numeric(res$weights)'
    '), auto_unbox=TRUE, digits=15))'
)


def _run_r(method: str, conv_r: str = _CONV_R, max_iterations: int = 500) -> dict:
    """Run harvest in R via subprocess; return {max_error, status, iterations, rule, tol, weights}.

    conv_r is the literal R `convergence=` expression (e.g. 'list()' to
    exercise the per-method default rule).
    """
    r_script = _R_TEMPLATE.format(
        fixture_json=_FIXTURE_JSON,
        method=method,
        conv_r=conv_r,
        max_iterations=max_iterations,
    )
    proc = subprocess.run(
        ["Rscript", "-e", r_script],
        capture_output=True, text=True, timeout=90,
    )
    assert proc.returncode == 0, f"Rscript failed for method={method}:\n{proc.stderr}"
    return json.loads(proc.stdout.strip())


def _run_py(method: str, conv_py: dict = _CONV_PY, max_iterations: int = 500):
    """Run harvest in Python; return (weights_array, result_dict).

    conv_py is the Python `convergence=` dict (e.g. {} to exercise the
    per-method default rule).
    """
    df = _make_py_df()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = harvest(df, _TARGETS, method=method, max_iterations=max_iterations,
                      convergence=conv_py, attach_weights=True)
    return res["weights"].to_numpy(), res.attrs.get("result", {})


def _assert_parity(method: str, conv_py: dict = _CONV_PY, conv_r: str = _CONV_R):
    w_py, ri_py = _run_py(method, conv_py)
    assert ri_py.get("max_error", 1.0) < _CONV_TOL, (
        f"Python {method} did not converge: max_error={ri_py.get('max_error')}"
    )
    r_out = _run_r(method, conv_r)
    assert r_out["max_error"] < _CONV_TOL, (
        f"R {method} did not converge: max_error={r_out['max_error']}"
    )
    w_r = np.array(r_out["weights"])
    assert len(w_py) == len(w_r), (
        f"{method}: length mismatch Python={len(w_py)} R={len(w_r)}"
    )
    assert np.allclose(w_r, w_py, rtol=1e-6, atol=0.0), (
        f"{method} R↔Python mismatch: max|Δw|={np.max(np.abs(w_r - w_py)):.3e}"
    )


# ---------------------------------------------------------------------------
# Per-solver tests
# ---------------------------------------------------------------------------

def test_greg_parity():
    """greg: R↔Python weights match to rtol=1e-6.

    greg is a one-shot linear solver (1 iter); max_error ~0.005 is the
    chi2-scaled residual. _CONV_TOL=0.01 covers it.
    """
    _assert_parity("greg")


def test_newton_kl_parity():
    """newton_kl: R↔Python weights match to rtol=1e-6."""
    _assert_parity("newton_kl")


def test_newton_kl_spent_budget_parity():
    """GH1-F14: R and Python stop newton_kl at the same max_iterations with status 4."""
    w_py, ri_py = _run_py("newton_kl", max_iterations=1)
    r_out = _run_r("newton_kl", max_iterations=1)
    assert (r_out["status"], r_out["iterations"]) == (4, 1)
    assert (ri_py["status"], ri_py["iterations"]) == (4, 1)
    np.testing.assert_allclose(np.array(r_out["weights"]), w_py, rtol=1e-6, atol=0.0)


def test_logit_parity():
    """logit: R↔Python weights match to rtol=1e-6 (explicit improvement spec)."""
    _assert_parity("logit")


def test_logit_default_rule_parity():
    """logit with NO explicit rule: R↔Python weights match to rtol=1e-6.

    Locks the per-method DEFAULT-rule resolution: harvest(..., method="logit",
    convergence=list()/{}) must resolve to the SAME (metric, rule, tol) on both
    bindings. Both resolve metric=max_err (int 0), rule=improvement (int 1),
    pct_tol=0.001 — so the shared C++ core stops at the identical iterate and
    returns byte-identical weights over the shared fixture.

    This is the regression guard for leafblower-6uhm.2: an earlier comment in
    this file claimed R logit defaulted to rule="threshold" while Python
    defaulted to rule="improvement". That mismatch never existed on a shared
    fixture (the apparent divergence was RNG in non-shared test data); this test
    pins the default-rule alignment so any future drift fails loudly.

    GH1-F34: logit reports the test it stops on, an absolute threshold. The
    tolerance shows which rule was resolved: improvement gives the fallback 1e-6,
    a drift to threshold gives pct_tol 0.001. Weight parity alone can miss that.
    """
    _, ri_py = _run_py("logit", conv_py={})
    r_out = _run_r("logit", conv_r="list()")
    used = ri_py["convergence_used"]
    assert (used["rule"], used["tol"]) == ("threshold", 1e-6)
    assert (r_out["rule"], r_out["tol"]) == ("threshold", 1e-6)
    # Weight parity over the shared fixture.
    _assert_parity("logit", conv_py={}, conv_r="list()")


def test_chebyshev_parity():
    """chebyshev: R↔Python weights match to rtol=1e-6."""
    _assert_parity("chebyshev")


def test_greenkhorn_parity():
    """greenkhorn: R↔Python weights match to rtol=1e-6.

    sum(w) = n at the exit, as for every solver.
    Parity assertion is still valid: both sides call the same C++ core.
    max_error precheck uses the marginal-error metric, not sum-of-weights.
    """
    _assert_parity("greenkhorn")


def test_raking_parity():
    """raking: R↔Python weights match to rtol=1e-6."""
    _assert_parity("raking")


def test_sinkhorn_parity():
    """sinkhorn: R↔Python weights match to rtol=1e-6.

    sum(w) = n at the exit, as for every solver.
    Parity assertion is still valid: both sides call the same C++ core.
    max_error precheck uses the marginal-error metric, not sum-of-weights.
    """
    _assert_parity("sinkhorn")


def test_raking_default_rule_parity():
    """raking with NO explicit rule: R↔Python weights match to rtol=1e-6.

    Locks the per-method DEFAULT-rule resolution: harvest(..., method="raking",
    convergence=list()/{}) must resolve to the SAME (metric, rule, tol) on both
    bindings, per the same reasoning as test_logit_default_rule_parity. On this
    fixture both bindings converge to ~1e-16, so weight parity alone cannot
    distinguish a threshold-rule default from an improvement-rule default
    (both stop at the same iterate) — the resolved rule string is therefore
    asserted separately, on both bindings, before delegating to
    _assert_parity for the weights.
    """
    # Resolved-rule lock: both bindings must default raking to "improvement".
    _, ri_py = _run_py("raking", conv_py={})
    assert ri_py.get("convergence_used", {}).get("rule") == "improvement", (
        f"Python raking default rule = "
        f"{ri_py.get('convergence_used', {}).get('rule')!r}, expected 'improvement'"
    )
    r_out = _run_r("raking", conv_r="list()")
    assert r_out.get("rule") == "improvement", (
        f"R raking default rule = {r_out.get('rule')!r}, expected 'improvement'"
    )
    # Weight parity over the shared fixture.
    _assert_parity("raking", conv_py={}, conv_r="list()")


def test_sinkhorn_default_rule_parity():
    """sinkhorn with NO explicit rule: R↔Python weights match to rtol=1e-6.

    Locks the per-method DEFAULT-rule resolution, mirroring
    test_logit_default_rule_parity. sinkhorn converges to ~1e-16 on this
    fixture, so weight parity alone cannot distinguish a rule divergence —
    the resolved rule string is asserted on both bindings before the weight
    comparison.
    """
    # Resolved-rule lock: both bindings must default sinkhorn to "improvement".
    _, ri_py = _run_py("sinkhorn", conv_py={})
    assert ri_py.get("convergence_used", {}).get("rule") == "improvement", (
        f"Python sinkhorn default rule = "
        f"{ri_py.get('convergence_used', {}).get('rule')!r}, expected 'improvement'"
    )
    r_out = _run_r("sinkhorn", conv_r="list()")
    assert r_out.get("rule") == "improvement", (
        f"R sinkhorn default rule = {r_out.get('rule')!r}, expected 'improvement'"
    )
    # Weight parity over the shared fixture.
    _assert_parity("sinkhorn", conv_py={}, conv_r="list()")


def test_logit_cap_1e308_parity():
    """GH1-F85: R and Python give one status and one set of weights at max_weight 1e308."""
    a = ["1"] * 90 + ["2"] * 10
    b = ["x"] * 85 + ["y"] * 5 + ["x"] * 5 + ["y"] * 5
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = harvest(pd.DataFrame({"a": pd.Categorical(a), "b": pd.Categorical(b)}),
                      {"a": {"1": .5, "2": .5}, "b": {"x": .9, "y": .1}},
                      method="logit", max_weight=1e308, min_weight=.2, attach_weights=True)
    r_script = (
        'df <- data.frame(a=factor(rep(c("1","2"), c(90,10))),'
        ' b=factor(rep(c("x","y","x","y"), c(85,5,5,5))));'
        ' res <- suppressWarnings(leafblower::harvest(df,'
        ' list(a=c("1"=.5,"2"=.5), b=c(x=.9,y=.1)), method="logit",'
        ' max_weight=1e308, min_weight=.2));'
        ' cat(jsonlite::toJSON(list(status=attr(res,"result")$status,'
        ' weights=as.numeric(res$weights)), auto_unbox=TRUE, digits=15))'
    )
    proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True, timeout=90)
    assert proc.returncode == 0, proc.stderr
    r_out = json.loads(proc.stdout.strip())
    assert res.attrs["result"]["status"] == r_out["status"]
    np.testing.assert_allclose(res["weights"].to_numpy(), r_out["weights"], rtol=1e-6, atol=0.0)
