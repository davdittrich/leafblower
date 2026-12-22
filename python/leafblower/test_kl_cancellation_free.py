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
    "raking", "greenkhorn", "sinkhorn", "greg", "chebyshev", "logit", "oris", "oris_soft",
    pytest.param("newton_kl", marks=pytest.mark.xfail(
        strict=True, reason="newton_kl never sets kl; leafblower-l73k (GH1-F8) fixes it"))])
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
