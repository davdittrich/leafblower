"""GH1-F38: a history rule ends no run of oris, raking, sinkhorn or greenkhorn that misses its
tolerance while its log factors still move the cells toward a solution
(mirror of tests/testthat/test-still-moving.R)."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import shutil
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

SWEEPS = ["oris", "raking", "sinkhorn", "greenkhorn"]
DF = pd.DataFrame({"a": ["1", "1", "2", "2"], "b": ["1", "2", "1", "2"]})
N22 = {"a": {"1": .75, "2": .25}, "b": {"1": .25, "2": .75}}
RS = pd.DataFrame({"p": ["a", "b", "a", "b"], "q": ["x", "y", "y", "z"]})
RS_T = {"p": {"a": .75, "b": .25}, "q": {"x": .5, "y": .375, "z": .125}}


def _run(method, df, targets, w=None, cap=np.inf, it=500, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, targets, method=method, min_weight=0.0, max_weight=cap,
                      design_weights=None if w is None else np.array(w), max_iterations=it,
                      attach_weights=False, **kw)
    return np.asarray(out["weights"], dtype=float), out["result"]


def _solves(out, answer):
    w, r = out
    assert r["status"] == 0
    np.testing.assert_allclose(w, answer, atol=1e-4)
    assert w.sum() == pytest.approx(len(w), rel=1e-12)


@pytest.mark.parametrize("method,kw", [(m, {}) for m in SWEEPS] +
                         [(m, {"accelerate": True}) for m in ("raking", "greenkhorn")])
def test_f38_tiny_cell_reaches_its_target(method, kw):
    _solves(_run(method, DF, N22, [1, 1e-20, 1e-20, 1], **kw), [1, 2, 0, 1])


@pytest.mark.parametrize("method", ["oris", "sinkhorn"])
@pytest.mark.parametrize("e", [1e-40, 1e-300])
def test_f38_factors_move_while_the_cells_sit_at_the_cap(method, e):
    tg = {"a": {"1": .6, "2": .4}, "b": {"1": .5, "2": .5}}
    _solves(_run(method, DF, tg, [e, 4 / 3, 4 / 3, 4 / 3], 1.3), [1.1, 1.3, .9, .7])


@pytest.mark.parametrize("method", SWEEPS)
def test_f38_slow_growth_needs_its_budget(method):
    for e in (1e-300, 1e-310):
        _solves(_run(method, RS, RS_T, [e, e, 3, 1], 20, 3000), [2, .5, 1, .5])
    assert _run(method, RS, RS_T, [1e-300, 1e-300, 3, 1], 20)[1]["status"] == 4


def test_f38_sinkhorn_skips_a_category_only_at_mass_0():
    df = pd.DataFrame({"g": ["a", "b", "b", "b"]})
    _solves(_run("sinkhorn", df, {"g": {"a": .5, "b": .5}}, [1, 1e-310, 1e-310, 1e-310]),
            [2, 2 / 3, 2 / 3, 2 / 3])


@pytest.mark.parametrize("method", SWEEPS)
@pytest.mark.parametrize("cap", [np.inf, 2.5])
def test_f38_run_that_only_empties_the_named_rows_ends_early(method, cap):
    df = pd.DataFrame({"a": ["1", "2", None], "b": ["1", "2", None]})
    r = _run(method, df, N22, cap=cap)[1]
    assert r["status"] in (5, 6) and r["iterations"] <= 50


_PROOF = """
#include "calib_dispatch.hpp"
int main() {
    // n = 3, one cell per category, targets (.5, .5), no cap: (1.5, 1.5) meets them.
    const double t[2] = {.5, .5};
    const double* targets[1] = {t};
    const int counts[1] = {2};
    lbw::CalibState st{};
    st.n = 3; st.K = 1; st.cat_counts = counts; st.targets = targets;
    lbw::CellTable ct{};
    ct.M_cell = 2; ct.has_na = {0}; ct.g_per_cell = {{0, 1}};
    const std::vector<int> off{0};
    const std::vector<double> L(2, 0.0), U(2, 1e300);
    const auto proof = [&](double a, double b, const std::vector<double>& cap) {
        return lbw::proven_out_of_reach(st, ct, off, {a, b}, L, cap);
    };
    for (double d : {DBL_TRUE_MIN, 3 * DBL_TRUE_MIN, 1e-310, 1e-300, 1e-20, 1.0})
        if (proof(d, d, U) || proof(d, -d, U) || proof(-d, -d, U)) return 1;
    return proof(1.0, 0.0, {1.0, 3.0}) && !proof(1.0, 0.0, {1.5, 3.0}) ? 0 : 2;  // category 1 needs 1.5
}
"""


def test_f38_proof_holds_with_subnormal_factors(tmp_path):
    """The factors (d, d) with d = 2^-1074 round r'T to 4 d against the bound 3 d. No public call gives
    such factors, so this compiles the header."""
    cxx = os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++")
    src = Path(__file__).resolve().parents[2] / "src"
    if cxx is None or not src.is_dir():
        pytest.skip("needs a C++ compiler and the sources")
    (tmp_path / "lbw_config.h").write_text("")
    (tmp_path / "proof.cpp").write_text(_PROOF)
    subprocess.run([*cxx.split(), "-std=c++17", "-O1", "-DLBW_NO_R", "-DLBW_HAS_OMP_SIMD=0", "-DLBW_HAS_OMP=0",
                    "-DLBW_HAS_GLIBC_MVEC=0", f"-I{tmp_path}", f"-I{src}", str(tmp_path / "proof.cpp"),
                    "-o", str(tmp_path / "proof")], check=True)
    assert subprocess.run([str(tmp_path / "proof")]).returncode == 0
