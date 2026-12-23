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
    # Within 500 plain sweeps only the refinement of oris meets the tolerance.
    r = _run(method, RS, RS_T, [1e-300, 1e-300, 3, 1], 20, accelerate=False)[1]
    assert r["status"] == (0 if method == "oris" else 4)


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


def _runs(tmp_path, code):
    """Compiles code against the core headers and returns the exit code of the program."""
    cxx = os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++")
    src = Path(__file__).resolve().parents[2] / "src"
    if cxx is None or not src.is_dir():
        pytest.skip("needs a C++ compiler and the sources")
    # Without the lbw_config.h of a build in the source tree: its settings need the flags of that build.
    shutil.copytree(src, tmp_path / "src", ignore=lambda _, names: [f for f in names if not f.endswith((".h", ".hpp"))
                                                                    or f == "lbw_config.h"])
    (tmp_path / "src" / "lbw_config.h").write_text("")
    (tmp_path / "proof.cpp").write_text(code)
    subprocess.run([*cxx.split(), "-std=c++17", "-O1", "-DLBW_NO_R", "-DLBW_HAS_OMP_SIMD=0", "-DLBW_HAS_OMP=0",
                    "-DLBW_HAS_GLIBC_MVEC=0", f"-I{tmp_path / 'src'}", str(tmp_path / "proof.cpp"),
                    "-o", str(tmp_path / "proof")], check=True)
    return subprocess.run([str(tmp_path / "proof")]).returncode


def test_f38_proof_holds_with_subnormal_factors(tmp_path):
    """The factors (d, d) with d = 2^-1074 round r'T to 4 d against the bound 3 d. No public call gives
    such factors, so this compiles the header."""
    assert _runs(tmp_path, _PROOF) == 0


_SWEEP = """
#include "dual_sweep.hpp"
#include <cstdio>
using namespace lbw;
constexpr double u = DBL_TRUE_MIN;
// One margin with the categories g (-1 = missing), the design masses D and the targets t; caps cap.
struct Problem {
    std::vector<double> t, D; std::vector<int> g; double cap;
    const double* targets[1]; int counts[1];
    CalibState st{}; CellTable ct{};
    Problem(std::vector<double> t_, std::vector<double> D_, std::vector<int> g_, double cap_, double B)
        : t(t_), D(D_), g(g_), cap(cap_), targets{t.data()}, counts{(int)t.size()} {
        const int M = (int)D.size();
        st.n = M; st.K = 1; st.cat_counts = counts; st.targets = targets; st.min_weight = 0.0; st.max_weight = cap;
        ct.M_cell = M; ct.g_per_cell = {g}; ct.n_per_cell.assign(M, 1); ct.n_supported_per_cell.assign(M, 1);
        ct.W_input = B; ct.has_na = {0};
        for (int j : g) if (j < 0) ct.has_na[0] = 1;
    }
};
double dual(const DualSweep& s) {  // no caps
    double h = 0.0;
    for (std::size_t i = 0; i < s.t.size(); i++) h += s.B * s.t[i] * s.lf[i];
    std::vector<double> e(s.M);
    slot_sums(s.st, s.ct, s.off.data(), s.lf.data(), 0, s.M, e.data());
    for (int c = 0; c < s.M; c++) h -= std::exp(std::log(s.D[c]) + e[c]);
    return h;
}
int main() {
    {   // the step log(T / S) = 718.8 of the first category is above log(DBL_MAX)
        Problem p({.01, .99}, {u, 1e-6, 3 - 1e-6}, {0, 1, -1}, 1e300, 3);
        DualSweep s(p.st, p.ct, p.D);
        for (int i = 0; i < 3; i++) {
            const double h = dual(s);
            margin_step(s, 0);
            for (double f : s.f) if (!std::isfinite(f)) return 1;
            if (!(dual(s) >= h - 1e-12)) return 2;
            std::vector<double> Y(3);
            end_sweep(s, Y);
        }
        if (std::fabs(s.X[0] / s.X[1] * 99.0 - 1.0) > 1e-9) return 3;
    }
    {   // the mass that the named rows take, 1.38 u, rounds to 0 in the projection
        Problem p({.1, .9}, {u, u, 3}, {0, 1, -1}, 1e300, 3);
        DualSweep s(p.st, p.ct, p.D);
        margin_step(s, 0);
        for (double v : s.lf) if (!std::isfinite(v)) return 4;
        if (std::fabs(s.lf[1] - s.lf[0] - std::log(9.0)) > 1e-9) return 5;
    }
    {   // direction u: the bound 3 * 1.25 u rounds to 3 u, the side of the targets, 3.75 u, to 4 u
        Problem p({3.75 / 4, .25 / 4}, {1, 1, 1, 1}, {0, 0, 0, 1}, 1.25, 4);
        DualSweep s(p.st, p.ct, p.D);
        s.d = {u, 0.0, 0.0};
        dual_move(s, false);
        if (s.unreachable) return 6;
    }
    {   // direction u: the slope 3.4 u - 3.75 u rounds to 0
        Problem p({3.4 / 4, .6 / 4}, {1.25, 1.25, 1.25, .25}, {0, 0, 0, 1}, 1e300, 4);
        DualSweep s(p.st, p.ct, p.D);
        s.d = {u, 0.0, 0.0};
        if (dual_move(s, true) || s.unreachable) return 7;
    }
    return 0;
}
"""


def test_f106_steps_guard_and_proof_hold_for_subnormal_values(tmp_path):
    assert _runs(tmp_path, _SWEEP) == 0


def test_f106_sweep_keeps_a_tiny_mass():
    """Fixture W; the exact weights are 3 (t, .5 - t, .5)."""
    df = pd.DataFrame({"p": ["a", "a", "b"], "q": ["x", "y", "y"]})
    for t in (.001, .01):
        for e in (1e-290, 1e-300):
            w, r = _run("oris", df, {"p": {"a": .5, "b": .5}, "q": {"x": t, "y": 1 - t}}, [e, 1, 2])
            assert r["status"] == 0 and r["iterations"] <= 20
            np.testing.assert_allclose(w, [3 * t, 1.5 - 3 * t, 1.5], atol=1e-9)


def test_f106_factor_of_a_subnormal_mass_is_finite():
    """Fixture OVF, 2 rows per cell: the exact weights are 8 times the product of the targets."""
    df = pd.DataFrame([(p, q, r) for p in "ab" for q in "ab" for r in "ab"] * 2, columns=list("pqr"))
    tg = {"p": {"a": .4, "b": .6}, "q": {"a": .45, "b": .55}, "r": {"a": .3, "b": .7}}
    w, r = _run("oris", df, tg, np.where(df["p"] == "a", 1e-310, 1.0))
    assert r["status"] == 0
    np.testing.assert_allclose(w, 8 * df["p"].map(tg["p"]) * df["q"].map(tg["q"]) * df["r"].map(tg["r"]), atol=1e-9)


GX_T = {"a": {"1": .6, "2": .4}, "b": {"1": .5, "2": .5}}


def test_f103_refinement_lets_an_empty_cell_come_back():
    """Fixture KLZ: the slope of the margin KL is 0 at a share of .05 for row 1."""
    df = pd.DataFrame({"g": ["a", "b", "b", "b"], "h": ["h1", "h2", "h2", "h2"]})
    w, r = _run("oris", df, {"g": {"a": .1, "b": .9}, "h": {"h1": 1e-300, "h2": 1}}, [1e-100, 4 / 3, 4 / 3, 4 / 3])
    assert r["status"] == 6
    np.testing.assert_allclose(w, [.2, 3.8 / 3, 3.8 / 3, 3.8 / 3], atol=1e-5)


def test_f103_sweeps_go_on_to_the_closest_weights():
    w, r = _run("oris", DF, GX_T, [1e-40, 4 / 3, 4 / 3, 4 / 3], 1.3)
    assert r["status"] == 0
    np.testing.assert_allclose(w, [1.1, 1.3, .9, .7], atol=1e-9)


def test_f103_status_0_needs_the_selected_rule():
    d, kl = [2, 2**-1074, 1, 1], "marginal_kl"
    assert _run("oris", DF, GX_T, d, 1.5)[1]["status"] == 0
    both = {"metric": kl, "rule": "improvement", "tol": 1e-3, "absolute": 1e-6, "stop_when": "all"}
    assert _run("oris", DF, GX_T, d, 1.5, convergence=both)[1]["status"] == 4


def test_f10_sinkhorn_keeps_the_smallest_mass():
    df = pd.DataFrame({"a": ["a", "a", "b", "b"], "r": ["r1", "s", "s", "s"]})
    tg = {"a": {"a": .25, "b": .75}, "r": {"r1": .2, "s": .8}}
    _solves(_run("sinkhorn", df, tg, [2**-1074, 3, .5, .5], 5), [.8, .2, 1.5, 1.5])


_NORMAL_ROWS = """
#include "calib_dispatch.hpp"
#include <random>
#ifndef __SIZEOF_FLOAT128__
int main() { return 77; }
#else
using namespace lbw;
using Q = __float128;
// N of the rows S_j - t_j D against 128-bit sums over the cells, with one large target in each margin with missing
// rows. |error| / sqrt(N_ii N_jj) stays within the rounding of the sums: M cells, nn categories.
int main() {
    constexpr int M = 60, K = 4;
    const int counts[K] = {4, 20, 3, 2}, off[K] = {0, 4, 24, 27}, nn = 29;
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    for (double rest : {1e-2, 1e-6, 1e-10, 1e-13}) for (int run = 0; run < 50; run++) {
        std::vector<std::vector<double>> t(K);
        const double* targets[K];
        CellTable ct{};
        ct.M_cell = M; ct.has_na = {1, 1, 0, 1};
        std::vector<double> D(M);
        for (double& d : D) d = std::pow(10.0, -15.0 * unif(rng));
        for (int k = 0; k < K; k++) {
            t[k].assign(counts[k], rest / (counts[k] - 1));
            t[k][0] = 1.0 - rest;
            targets[k] = t[k].data();
            std::vector<int> g(M);
            for (int& j : g) j = unif(rng) < .5 ? 0 : static_cast<int>(unif(rng) * (counts[k] + ct.has_na[k])) - ct.has_na[k];
            ct.g_per_cell.push_back(g);
        }
        CalibState st{};
        st.K = K; st.cat_counts = counts; st.targets = targets;
        std::vector<double> N(nn * nn, 0.0), e(nn + K, 0.0);
        for (int c = 0; c < M; c++) for (int k = 0; k < K; k++) {
            const int a = ct.g_per_cell[k][c];
            e[a < 0 ? nn + k : off[k] + a] += D[c];
            for (int l = 0; l < K; l++)
                if (const int b = ct.g_per_cell[l][c]; a >= 0 && b >= 0) N[(off[k] + a) * nn + off[l] + b] += D[c];
        }
        std::vector<Q> R(nn * nn, 0), E(nn, 0);
        for (int c = 0; c < M; c++) {
            std::vector<Q> r(nn, 0);
            for (int k = 0; k < K; k++) for (int j = 0; j < counts[k]; j++) {
                const int g = ct.g_per_cell[k][c];
                r[off[k] + j] = Q(j == g) - (ct.has_na[k] && g >= 0 ? Q(t[k][j]) : Q(0));
            }
            for (int a = 0; a < nn; a++) {
                E[a] += Q(D[c]) * r[a];
                for (int b = 0; b < nn; b++) R[a * nn + b] += Q(D[c]) * r[a] * r[b];
            }
        }
        normal_rows(st, ct, off, N.data(), nn, e.data(), nullptr, 0.0);
        const double total = std::accumulate(D.begin(), D.end(), 0.0), eps = (M + nn) * DBL_EPSILON;
        for (int a = 0; a < nn; a++) {
            const double Raa = static_cast<double>(R[a * nn + a]);
            if (!(std::fabs(e[a] - static_cast<double>(E[a])) <= eps * std::sqrt(Raa * total))) return 1;
            for (int b = 0; b < nn; b++) {
                const double size = std::sqrt(Raa * static_cast<double>(R[b * nn + b]));
                if (!(std::fabs(static_cast<double>(Q(N[a * nn + b]) - R[a * nn + b])) <= eps * size)) return 2;
            }
        }
    }
    return 0;
}
#endif
"""


def test_matrix_of_margins_with_missing_rows_has_no_cancellation(tmp_path):
    code = _runs(tmp_path, _NORMAL_ROWS)
    if code == 77:
        pytest.skip("needs __float128")
    assert code == 0


_EXIT = """
#include "calib_dispatch.hpp"
#include "chebyshev.hpp"
#include "greg.hpp"
#include "logit_calib.hpp"
#include "newton_calib.hpp"
using namespace lbw;
void MarginGroups::sums(const double*, double*, double*) {}  // for the linker: this program has no groups
// Two rows with equal design weights and the targets (.5, .5) of a fit or (.9, .1) of a miss.
template <class Result> int exit_status(const char* failed, double t0) {
    const double t[2] = {t0, 1.0 - t0}, *targets[1] = {t};
    const int counts[1] = {2};
    double w[2] = {1.0, 1.0};
    CalibState st{};
    st.n = 2; st.K = 1; st.weights = w; st.cat_counts = counts; st.targets = targets; st.max_weight = 2.0;
    st.tol_abs = 1e-6; st.inner_max_iter = 500; st.convergence_cfg.absolute_tol = 1e-6;
    CellTable ct{};
    ct.M_cell = 2; ct.cell_of = {0, 1}; ct.g_per_cell = {{0, 1}}; ct.n_per_cell = {1, 1};
    ct.n_supported_per_cell = {1, 1}; ct.W_input = 2.0; ct.has_na = {0};
    const std::vector<double> D(w, w + 2);
    BestExit be(st, ct, D);
    Result res;
    res.base.failed = failed;
    newton_exit(st, be, res, 7);
    return res.base.iterations == 7 ? res.base.status : -1;
}
template <class Result> bool right() {
    return exit_status<Result>("part", .9) == RK_ERR_NOCONV && exit_status<Result>(nullptr, .9) == RK_ERR_STALL &&
           exit_status<Result>("part", .5) == RK_OK;
}
int main() {
    return right<ChebyshevResult>() && right<GregResult>() && right<LogitCalibResult>() && right<NewtonCalibResult>() ? 0 : 1;
}
"""


def test_newton_type_methods_end_with_status_1_after_a_numerical_failure_without_a_fit(tmp_path):
    assert _runs(tmp_path, _EXIT) == 0
