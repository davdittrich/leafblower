"""GH1-F62 (leafblower-5gyp.64): the reported kl keeps its accuracy near an exact fit.

Python mirror of tests/testthat/test-kl-cancellation-free.R, through every solver: the reported
kl is compared with the exact KL of the returned weights (rational shares, 80-digit logs). The
old term T * log((T + e) / (S + e)) has both signs near a fit, so its sum was rounding noise."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import warnings
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

_T = dict(zip("abcde", (.3, .25, .2, .15, .1)))


def _sqrt_exact_kl(w, df):
    """Root of the largest KL over the margins: sum of (s - t) - t log(s / t), t = T + e, s = S + e."""
    e, W, best = Fraction(1e-10), sum(map(Fraction, w)), Decimal(0)
    with localcontext() as ctx:
        ctx.prec = 80
        dec = lambda f: Decimal(f.numerator) / Decimal(f.denominator)
        for v in df:
            kl = Decimal(0)
            for c, T in _T.items():
                t = Fraction(T) + e
                s = sum(map(Fraction, w[(df[v] == c).to_numpy()])) / W + e
                kl += dec(s - t) - dec(t) * dec(s / t).ln()
            best = max(best, kl)
        return float(best.sqrt())


@pytest.mark.parametrize("method", [
    "raking", "greenkhorn", "sinkhorn", "greg", "chebyshev", "logit", "oris",
    "newton_kl"])
def test_reported_kl_is_the_kl_of_the_returned_weights(method):
    rng = np.random.default_rng(9)
    df = pd.DataFrame({f"m{k}": rng.choice(list("abcde"), 300) for k in range(5)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(df, {v: _T for v in df}, method=method, max_weight=10, min_weight=0,
                      max_iterations=500, attach_weights=False)
    kl = out["result"]["kl"]
    assert kl >= 0
    # Rounding moves a share by a relative g near 1e-15, so sqrt(kl), not kl, has a flat error.
    assert abs(np.sqrt(kl) - _sqrt_exact_kl(out["weights"], df)) <= 1e-14


@pytest.mark.parametrize("d", [1e-5, 1e-7, 1e-9])
@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn", "newton_kl"])
def test_the_objective_keeps_its_accuracy_near_the_design_weights(method, d):
    """GH1-F74 (leafblower-5gyp.74): the weight KL is a sum of terms >= 0."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(pd.DataFrame({"a": ["x", "y"]}), {"a": {"x": .5 + d / 2, "y": .5 - d / 2}}, method=method,
                      min_weight=0, max_weight=5, attach_weights=False,
                      convergence={"metric": "max_err", "absolute": 1e-15})
    with localcontext() as ctx:
        ctx.prec = 80
        ws = [Decimal(float(w)) for w in out["weights"]]
        exact = float(sum(w * w.ln() - w + 1 for w in ws) / 2)
    assert abs(out["result"]["convergence_used"]["solver_objective"] / exact - 1) <= 1e-14
    assert abs(out["result"]["weight_kl"] / exact - 1) <= 1e-14  # the design weights are equal


def test_the_result_holds_the_quality_of_the_weights():
    df = pd.DataFrame({"a": list("xxxxxyyyzz") * 20})
    out = harvest(df, {"a": {"x": .4, "y": .35, "z": .25}}, attach_weights=False)
    w, r = out["weights"], out["result"]
    assert r["design_effect"] == pytest.approx(np.mean(w**2) / np.mean(w)**2, rel=1e-12)
    assert r["effective_observations"] == pytest.approx(w.sum()**2 / np.sum(w**2), rel=1e-12)
    assert r["weight_kl"] == pytest.approx(np.mean(w * np.log(w)), rel=1e-12)


@pytest.mark.parametrize("method", ["oris", "raking", "sinkhorn", "greenkhorn", "newton_kl"])
def test_a_row_with_design_weight_0_adds_nothing_to_the_objective(method):
    """GH1-F74: in unit mode it stays at min_weight in every solution, where its distance is infinite."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = harvest(pd.DataFrame({"a": list("xxxyyy")}), {"a": {"x": .5, "y": .5}}, method=method,
                      design_weights=np.array([0, 1.2, 1.2, 1.2, 1.2, 1.2]), min_weight=.2, bounds_mode="unit",
                      attach_weights=False)
    np.testing.assert_allclose(out["weights"], [.2, 1.4, 1.4, 1, 1, 1], rtol=1e-7)
    # the sum of w log(w / d) - w + d over the five rows with design weight, over n
    exact = (2.8 * np.log(7 / 6) - 3 * np.log(1.2) + .2) / 6
    assert out["result"]["convergence_used"]["solver_objective"] == pytest.approx(exact, rel=1e-6)
