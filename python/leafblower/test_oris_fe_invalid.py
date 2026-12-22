"""GH1-F33 (leafblower-5gyp.35): ORIS never forms 1/0, 0*Inf, -Inf-(-Inf) or log(0).
Owner: oris_solve (src/oris.cpp). Reads the sticky x87/SSE flags through libm."""

import ctypes
import ctypes.util
import os
import platform

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pytest

from leafblower._leafblower import calibrate

pytestmark = pytest.mark.skipif(
    platform.machine() not in ("x86_64", "AMD64") or ctypes.util.find_library("m") is None,
    reason="FE_* bit values below are the x86-64 glibc ones")

_libm = ctypes.CDLL(ctypes.util.find_library("m"))
FE_INVALID, FE_DIVBYZERO = 0x01, 0x04
MASK = FE_INVALID | FE_DIVBYZERO
TRUE_MIN = 5e-324  # 2^-1074


def _flags(fx, alg, path, monkeypatch, **extra):
    n, gid, cats, tgt, design, max_weight = fx
    if path is None:
        monkeypatch.delenv("LBW_ORIS_FORCE_PATH", raising=False)
    else:
        monkeypatch.setenv("LBW_ORIS_FORCE_PATH", path)
    params = {"algorithm": alg, "max_weight": max_weight, "tol_abs": 1e-12, **extra}
    w = np.array(design, dtype=float)
    _libm.feclearexcept(0x3F)
    status, w_out, _res = calibrate(n, len(cats), w, gid, cats, tgt, params, None)
    raised = _libm.fetestexcept(MASK)  # read before any float formatting
    return raised, status, w_out


def _d2p():
    n = 300
    i = np.arange(n)
    gid = [(i % 3).astype(np.int32), (i % 2).astype(np.int32)]
    design = 0.2 + (37 * i) % 11
    tgt = [np.array([.6, .4, 0.0]), np.array([.5, .5])]
    return n, gid, [3, 2], tgt, design, 50.0


def _control():
    n = 300
    i = np.arange(n)
    gid = [(i % 3).astype(np.int32), (i % 2).astype(np.int32)]
    design = 0.2 + (37 * i) % 11
    tgt = [np.array([.5, .3, .2]), np.array([.55, .45])]
    return n, gid, [3, 2], tgt, design, 5.0


def _c2():  # uniform design, same margins as d2p (the T1.B rebuild runs with homotopy)
    n = 300
    i = np.arange(n)
    gid = [(i % 3).astype(np.int32), (i % 2).astype(np.int32)]
    tgt = [np.array([.6, .4, 0.0]), np.array([.5, .5])]
    return n, gid, [3, 2], tgt, np.ones(n), 2.0


def _z0():  # zero-design zero-target bucket (F10 exposes it)
    gid = [np.array([0, 0, 1, 1, 2, 2], dtype=np.int32), np.array([0, 1, 0, 1, 0, 1], dtype=np.int32)]
    tgt = [np.array([.5, .5, 0.0]), np.array([.5, .5])]
    return 6, gid, [3, 2], tgt, [1, 1, 1, 1, 0, 0], 5.0


def _underflow():  # positive target whose scaled mass T * W_input rounds to 0
    gid = [np.array([0, 1], dtype=np.int32)]
    return 2, gid, [2], [np.array([TRUE_MIN, 1.0])], [0.125, 0.125], 5.0


def _zero_step():  # four unit rows, two cells: n / M_cell = 2 takes the log path unforced
    gid = [np.array([0, 0, 1, 1], dtype=np.int32)]
    return 4, gid, [2], [np.array([0.0, 1.0])], np.ones(4), 5.0


def _tiny_target():  # GH1-F6: the factor of category 0 is subnormal, so 1 / f overflows
    gid = [np.array([0, 1], dtype=np.int32)]
    return 2, gid, [2], [np.array([1e-310, 1.0])], np.ones(2), 1.5


def _wide():  # GH1-F72: a category has 4 or more cells, so -Inf log masses sit in the vector exp
    i = np.arange(300)
    gid = [(i % 5).astype(np.int32), (i % 2).astype(np.int32)]
    tgt = [np.array([0.0, .3, .3, .2, .2]), np.array([.5, .5])]
    return 300, gid, [5, 2], tgt, 0.2 + (37 * i) % 11, 1.5


FIXTURES = {"d2p": _d2p, "control": _control, "z0": _z0, "underflow": _underflow}
ALGS = [1]  # oris


@pytest.mark.parametrize("alg", ALGS)
@pytest.mark.parametrize("path", ["linear", "log"])
@pytest.mark.parametrize("fx", ["d2p", "control", "z0", "underflow"])
def test_oris_forms_no_invalid_or_divbyzero(fx, path, alg, monkeypatch):
    raised, status, w = _flags(FIXTURES[fx](), alg, path, monkeypatch)
    assert raised == 0, (fx, path, alg, raised)
    assert np.all(np.isfinite(w))


@pytest.mark.parametrize("max_weight", [1.5, 50.0])
def test_log_sweep_keeps_minus_inf_from_the_vector_exp(max_weight, monkeypatch):
    raised, _s, w = _flags((*_wide()[:5], max_weight), 1, "log", monkeypatch)
    assert raised == 0
    assert np.all(np.isfinite(w))


@pytest.mark.parametrize("alg", ALGS)
@pytest.mark.parametrize("path", ["linear", "log"])
@pytest.mark.parametrize("extra", [{"homotopy_levels": 3}, {"sor_enabled": 1}, {"bounds_mode": 1}])
def test_d2p_no_flags_with_overlays(path, alg, extra, monkeypatch):
    raised, _s, _w = _flags(_d2p(), alg, path, monkeypatch, **extra)
    assert raised == 0, (path, alg, extra, raised)


@pytest.mark.parametrize("fx", ["d2p", "underflow"])
def test_chebyshev_oris_fallback_no_flags(fx, monkeypatch):
    # chebyshev falls back into oris_solve; the same sweeps run there
    raised, _s, _w = _flags(FIXTURES[fx](), 5, None, monkeypatch)
    assert raised == 0, (fx, raised)


@pytest.mark.parametrize("alg", [1, 5])  # oris, chebyshev (its oris warm start)
@pytest.mark.parametrize("path", [None, "linear"])
def test_subnormal_linear_factor_no_flags(path, alg, monkeypatch):
    raised, _s, w = _flags(_tiny_target(), alg, path, monkeypatch, min_weight=0.1)
    assert raised == 0, (path, alg, raised)
    assert np.all(np.isfinite(w))


@pytest.mark.parametrize("alg", ALGS)
def test_t1b_rebuild_keeps_zeroed_factor_at_zero(alg, monkeypatch):
    # the T1.B correction scales the factors; a zeroed one must stay 0 without a log or a 1/0
    raised, _s, _w = _flags(_c2(), alg, "linear", monkeypatch, homotopy_levels=3,
                            homotopy_start_factor=0.5)
    assert raised == 0, (alg, raised)


@pytest.mark.parametrize("alg", ALGS)
def test_zero_sor_step_on_zero_target_forms_no_nan(alg, monkeypatch):
    # sor = {"omega_init": 0} as harvest() passes it: a zero log step must not form 0 * -Inf
    raised, _s, w = _flags(_zero_step(), alg, None, monkeypatch, sor_enabled=1, sor_auto=1,
                           sor_omega_init=0.0)
    assert raised == 0, (alg, raised)
    assert np.all(np.isfinite(w))
