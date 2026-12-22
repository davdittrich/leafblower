"""CR-D6 (leafblower-j7x8.6): newton_kl populates an identical, complete result-field
set whether reached via explicit RK_ALG_NEWTON_KL or via the AUTO fallback.

Before the fix the explicit c_api branch omitted mean_error/kl/chi2/l1_weight_change/
grake_norm/convergence_solver_objective (leaving
convergence_solver_objective at its Inf sentinel), and the AUTO-fallback branch
dropped grake_norm and left the abandoned ORIS primary's sor_*/homotopy_*
diagnostics stale. Both c_api paths now route through the shared
pack_newton_result_c helper, so the field set is complete and the ORIS-only fields
read their documented non-ORIS defaults.

The explicit branch is reachable through the public harvest() API. AUTO is R-only at
the wrapper layer, so the c_api AUTO-fallback branch is exercised via the low-level
_leafblower.calibrate binding with algorithm=0 (RK_ALG_AUTO).
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings

import numpy as np
import pandas as pd

from leafblower import harvest
from leafblower._leafblower import calibrate

RK_ALG_NEWTON_KL = 11
RK_ALG_AUTO = 0

# ORIS-only diagnostics and their documented non-ORIS defaults (leafblower.h).
# newton_kl owns none of these, so both the explicit and fallback paths must
# report exactly these values.
ORIS_DEFAULTS = {
    "min_alpha_seen": 1.0,
    "final_alpha": 1.0,
    "homotopy_final_factor": 1.0,
    "homotopy_levels_used": 0,
    "greedy_sweeps_taken": 0,
    "eta_final": 0.0,
    "sor_min_omega": 1.0,
    "sor_omega_mean": 1.0,
    "sor_n_damped": 0,
    "sor_any_latched": 0,
}


def _assert_complete_newton_fields(r, label):
    # Base fields the explicit branch previously omitted must now be populated.
    assert np.isfinite(r["convergence_solver_objective"]), (
        f"{label}: convergence_solver_objective must be finite (was Inf/omitted "
        f"pre-D6), got {r['convergence_solver_objective']}"
    )
    for k in ("mean_error", "kl", "chi2", "l1_weight_change", "grake_norm"):
        assert k in r, f"{label}: missing base field {k}"
        assert np.isfinite(r[k]), f"{label}: base field {k} not finite: {r[k]}"
    # GH #1 F89: no result names a "minimized metric".
    assert "convergence_minimized_metric" not in r, label
    # ORIS-only diagnostics at documented non-ORIS defaults (no stale ORIS state).
    for k, v in ORIS_DEFAULTS.items():
        assert r[k] == v, f"{label}: ORIS-only {k}={r[k]}, expected default {v}"


def test_explicit_newton_kl_populates_complete_fields():
    rng = np.random.RandomState(1)
    n = 300
    df = pd.DataFrame({
        "a": rng.choice(["x", "y"], n),
        "b": rng.choice(["p", "q"], n),
        "c": rng.choice(["m", "o"], n),
    })
    tg = {"a": {"x": .5, "y": .5}, "b": {"p": .5, "q": .5}, "c": {"m": .5, "o": .5}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = harvest(df, tg, method="newton_kl", max_iterations=50,
                    attach_weights=False)["result"]
    assert r["algorithm_used"] == RK_ALG_NEWTON_KL
    # harvest() nests the sor_* fields; the raw c_api result below keeps them flat.
    flat = {**r, **{f"sor_{k}": v for k, v in r["sor"].items()}}
    _assert_complete_newton_fields(flat, "explicit")
    assert "minimized_metric" not in r["convergence_used"]
    assert "objective" in r["convergence_used"]


def test_auto_fallback_newton_kl_via_c_api_zeroes_oris_extras():
    # ORIS misses its criterion in 50 sweeps, and the newton_kl retry fits better, so AUTO keeps
    # the retry (GH #1 T4b). Driven through the raw c_api binding because "auto" is disabled in
    # the harvest() wrapper.
    from leafblower.test_oris_best_reached import _KEEP, _keep, _raw
    _, r, _ = _raw(_keep(), algorithm=RK_ALG_AUTO, inner_max_iter=50, **_KEEP)
    assert r["algorithm_used"] == RK_ALG_NEWTON_KL, "AUTO must keep the better newton_kl retry"
    # Same completeness contract as the explicit branch, and no stale ORIS state
    # (homotopy_levels_used would be >=1 if the ORIS primary's value leaked through).
    _assert_complete_newton_fields(r, "auto-fallback")
