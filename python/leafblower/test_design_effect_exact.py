"""GH1-F59, F28, F44 (leafblower-5gyp.61, .30, .46): deff_H equals its exact rational value.

Reference: weighted least squares in fractions.Fraction. The bound is 1e-12 * deff_K."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from fractions import Fraction

import numpy as np
import pytest

from leafblower._leafblower import _design_effect

T = 2.0 ** -1074
B = 2.0 ** 1023
M = np.finfo(float).max


def _deff(w, y, codes, cats=None):
    codes = np.asarray(codes, dtype=np.int32).reshape(len(w), -1)
    cats = codes.max(axis=0) + 1 if cats is None else cats
    return _design_effect(np.asarray(w, dtype=float), np.asarray(y, dtype=float),
                          codes.ravel(), np.asarray(cats, dtype=np.int32), codes.shape[1])


def _exact(w, y, codes):
    """(deff_K, share): normal equations on all indicators; a dependent column has pivot 0."""
    codes = np.asarray(codes).reshape(len(w), -1)
    n, n_margins = codes.shape
    off = [0, *np.cumsum(codes.max(axis=0) + 1).tolist()]
    p = off[-1]
    cells = {}
    w2 = Fraction(0)
    for wi, yi, row in zip(w, y, codes.tolist()):
        wi, yi = Fraction(float(wi)), Fraction(float(yi))
        w2 += wi * wi
        c = cells.setdefault(tuple(row), [Fraction(0)] * 3)
        for j, term in enumerate((wi, wi * yi, wi * yi * yi)):
            c[j] += term
    sw, swy, swyy = (sum(c[j] for c in cells.values()) for j in range(3))
    G = [[Fraction(0)] * (p + 1) for _ in range(p + 1)]
    for row, (cw, cwy, _) in cells.items():
        cols = [off[k] + row[k] for k in range(n_margins)]
        for a in cols:
            for b in cols:
                G[a][b] += cw
            G[a][p] += cwy
            G[p][a] += cwy
    G[p][p] = swyy
    for j in range(p):
        if G[j][j] == 0:
            continue
        for i in range(j + 1, p + 1):
            if G[i][j] != 0:
                f = G[i][j] / G[j][j]
                G[i] = [a - f * b for a, b in zip(G[i], G[j])]
    return n * w2 / sw ** 2, G[p][p] / (swyy - swy ** 2 / sw)


def _check(w, y, codes, cats=None):
    kish, share = _exact(w, y, codes)
    r = _deff(w, y, codes, cats)
    assert abs(Fraction(r["deff_K"]) - kish) <= kish * Fraction(1, 10 ** 14)
    assert abs(Fraction(r["deff_H"]) - kish * share) <= kish * Fraction(1, 10 ** 12)


def _rows300():
    rng = np.random.default_rng(3)
    w = rng.uniform(.5, 2, 300)
    codes = np.column_stack([rng.integers(0, 3, 300), rng.integers(0, 4, 300)])
    return w, codes, rng.standard_normal(300)


# ── F59: range ───────────────────────────────────────────────────────────────
@pytest.mark.parametrize("w,y,codes", [
    ([1, 4, 1, 4], [2.0 ** 1022] * 4 + np.array([1, -1, 3, 0]) * 2.0 ** 970, [0, 0, 1, 1]),
    ([1, 1, 1, 1], np.array([1, -1, 3, 0]) * 2.0 ** 664, [0, 0, 1, 1]),
    ([T, B, B], [-B, B, B], [0, 0, 1]),
    ([1.5, 1.5, T], [2.0 ** 1000, 2.0 ** 1000, 0], [0, 1, 1]),
    ([1, 2, 3, 1], [T, 3 * T, 9 * T, 0], [0, 0, 1, 1]),
    ([1, 1, 1, 1, 1e-9, 1e-9], [0, 1, 2, 3, 1e6, 1.1e6], [0, 0, 0, 0, 1, 1]),
    ([T, 3 * T, 1.7, 1.7], [1, 5, 0, 0], [1, 1, 0, 0]),
    ([2.0 ** -55, M, M], [M, 1, 2], [0, 0, 1]),
    ([T, B, B], [-B, B, B], [[0, 0], [0, 0], [1, 1]]),
])
def test_range_rows(w, y, codes):
    _check(w, y, codes)


@pytest.mark.parametrize("e", [-51, -60, -200])
def test_review_light_direction(e):
    _check([2, 1, 2.0 ** e], [0, 0, 2.0 ** 25], [[0, 0], [1, 1], [1, 0]])


@pytest.mark.parametrize("margins", [1, 2])
def test_compensated_sums(margins):
    m = 2 ** 18
    y = np.concatenate([[0, 1, -1], np.tile([2.0 ** -27, -2.0 ** -27], m // 2), [1, -1]])
    codes = np.concatenate([np.zeros(m + 3, dtype=int), [1, 2]])
    _check(np.ones(m + 5), y, np.column_stack([codes] * margins))


def test_tiny_rows_move_the_mean():
    """2^20 rows of weight 2^-88 move the mean of the second category by 1/8 of its unit."""
    m = 2 ** 20
    w = np.concatenate([[2, 1], np.full(m, 2.0 ** -88)])
    y = np.concatenate([[0, 1], np.full(m, 1 + 2.0 ** 34)])
    _check(w, y, np.concatenate([[0], np.ones(m + 1, dtype=int)]))


# ── F59: light rows and rank ─────────────────────────────────────────────────
@pytest.mark.parametrize("e", [1e-11, 1e-20, 1e-60, 1e-300])
def test_light_row_breaks_a_nested_margin(e):
    w, codes, y = _rows300()
    codes = np.vstack([codes[:, [0, 0]], [0, 1]])
    _check(np.append(w, e), np.append(y, 30 / np.sqrt(e)), codes)


def test_light_rows_in_nested_margins():
    i = np.arange(8)
    y = [0, 1, 2, 3, 1, 2, 3, 5]
    _check([1] * 8 + [1e-8], y + [1e5], np.vstack([np.column_stack([i % 2, i % 2]), [0, 1]]))
    _check([1] * 8 + [1e-17], y + [1e9],
           np.vstack([np.column_stack([i % 2, np.ones(8, dtype=int)]), [0, 0]]))


def test_rank_behind_a_dependent_cell():
    _check([1, 2, 3, 4, 2.0 ** -130, 2.0 ** -130, 2.0 ** -131],
           [1, 0, 2, 5, 2.0 ** 65, 2.0 ** 66, -2.0 ** 65],
           [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1), (2, 0)])
    _check([B, B, 3 * T, 5 * T, T, 2 * T, 7 * T],
           [0, 0, 2.0 ** 1022, -2.0 ** 1021, 2.0 ** 1020, 1.7 * 2.0 ** 1021, -2.0 ** 1022],
           [(0, 0), (0, 0), (1, 1), (1, 2), (2, 1), (2, 2), (1, 1)])


def test_random_margins():
    rng = np.random.default_rng(1)
    for _ in range(40):
        n = int(rng.integers(8, 40))
        codes = np.column_stack([rng.integers(0, rng.integers(2, 5), n)
                                 for _ in range(rng.integers(1, 5))])
        w = rng.lognormal(0, rng.choice([0, 1, 6, 30, 120]), n)
        y = rng.standard_normal(n) / (np.sqrt(w) if rng.random() < .5 else 1)
        cats = np.maximum(codes.max(axis=0) + 1, 2)
        _check(w, y, codes, cats)
        assert _deff(2 * w, y, codes, cats) == _deff(w, y, codes, cats)


def test_nested_margins_equal_the_finest():
    r = np.random.default_rng(466)
    n = int(r.integers(50, 3000))
    g = int(r.integers(4, 40))
    a = r.integers(0, g, n)
    maps = [r.integers(0, r.integers(2, g), g) for _ in range(4)]
    w = r.lognormal(0, r.uniform(0, 6), n)
    y = r.standard_normal(n) + a * r.uniform(0, 100)
    nested = _deff(w, y, np.column_stack([m[a] for m in maps] + [a]), [g] * 5)
    alone = _deff(w, y, a, [g])
    assert abs(nested["deff_H"] - alone["deff_H"]) <= 1e-12 * alone["deff_K"]


def test_more_than_2048_levels():
    i = np.arange(4200)
    _check(np.ones(4200), i ** 2 % 11, i % 2100)


def test_1024_and_1025_levels():
    i = np.arange(1300)
    _check(1 + i % 3, i ** 2 % 11, np.column_stack([(i // 2) % 600, ((i + 1) // 2) % 600]),
           [1024, 1025])


def test_rows_without_weight():
    _check([0, 0, 1, 2, 1], [M, -M, 1, 2, 5], [0, 0, 1, 1, 2])


def test_more_key_space_than_64_bits():
    """70 binary margins that repeat 3 margins: the cells are the cells of the 3."""
    rng = np.random.default_rng(5)
    three = rng.integers(0, 2, (200, 3))
    w, y = rng.uniform(.5, 2, 200), rng.standard_normal(200)
    a, b = _deff(w, y, three[:, np.arange(70) % 3]), _deff(w, y, three)
    assert abs(a["deff_H"] - b["deff_H"]) <= 1e-12 * a["deff_K"]


# ── F28 and F44: unit and location of the outcome; the bound ─────────────────
@pytest.mark.parametrize("c", [1e-8, 1e8, 2.0 ** -1000, 2.0 ** 400, 2.0 ** 1000])
def test_outcome_scale(c):
    w, codes, y = _rows300()
    np.testing.assert_allclose(_deff(w, c * y, codes)["deff_H"], _deff(w, y, codes)["deff_H"],
                               rtol=1e-12, atol=0)


def test_constant_outcome():
    w, codes, _ = _rows300()
    r = _deff(w, np.full(300, 7.3), codes)
    assert r["deff_H"] == r["deff_K"]
    assert _deff([1, 4, 1, 4], [2.0 ** 1022] * 4, [0, 0, 1, 1])["deff_H"] == 1.36


def test_outcome_shift_exact():
    w, codes, y = _rows300()
    y = np.round(y * 2 ** 20) / 2 ** 20
    assert _deff(w, 2.0 ** 26 + y, codes)["deff_H"] == _deff(w, y, codes)["deff_H"]


def test_outcome_shift_large():
    w, codes, y = _rows300()
    _check(w, 1e8 + y, codes)


def test_never_above_kish():
    """The outcome is its own residual: the exact share is 1 up to rounding."""
    rng = np.random.default_rng(0)
    for _ in range(400):
        codes = rng.integers(0, 3, (12, 2))
        w, y = rng.uniform(.5, 2, 12), rng.standard_normal(12)
        X = np.hstack([np.eye(3)[codes[:, k]] for k in range(2)]) * np.sqrt(w)[:, None]
        y = y - X @ np.linalg.lstsq(X, y * np.sqrt(w), rcond=None)[0] / np.sqrt(w)
        r = _deff(w, y, codes, [3, 3])
        assert r["deff_H"] <= r["deff_K"]
