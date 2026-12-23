"""GH1-F78 (leafblower-5gyp.78): a plain oris call takes guarded over-relaxed steps between its sweeps
and ends them at the proof that the caps rule the targets out. The R twins are
tests/testthat/test-oris-over-relaxation.R and test-oris-tiny-mass.R."""

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

pytestmark = pytest.mark.filterwarnings("ignore::UserWarning")


def _capped(cap):
    """w is a product of category factors cut at the cap, so it is the solution for its own shares."""
    z = np.arange(400)
    d = pd.DataFrame({"a": z // 80, "b": ((z + 37 * (z % 3)) % 400) // 80,
                      "c": ((z + 61 * (z % 2)) % 400) // 100})
    w = np.exp(np.array([0, .8, -.5, 1.1, -.9])[d.a] + np.array([.6, -.7, .9, -.3, 0])[d.b]
               + np.array([-.4, .7, 0, .5])[d.c])
    for _ in range(200):
        w = np.minimum(w / w.mean(), cap)
    w = w / w.mean()
    tg = {v: {str(j): w[d[v] == j].sum() / 400 for j in range(d[v].max() + 1)} for v in d}
    return d.astype(str), w, tg


def _run(d, tg, budget, **kw):
    r = harvest(d, tg, method="oris", max_iterations=budget, min_weight=0, attach_weights=False, **kw)
    return r["weights"], r["result"]


@pytest.mark.parametrize("cap", [1.5, 1.8, 2, np.inf])
def test_oris_reaches_a_known_capped_solution_in_few_sweeps(cap):
    d, w, tg = _capped(cap)
    x, r = _run(d, tg, 5000, max_weight=w.max() * (1 + 1e-7) if np.isfinite(cap) else 1e6,
                convergence={"metric": "marginal_kl", "rule": "threshold", "tol": 1e-10})
    assert r["status"] == 0
    assert r["iterations"] <= 50
    assert np.abs(x - w).max() <= 1e-4


def test_oris_ends_at_the_proof_that_the_targets_are_out_of_reach():
    d, _, _ = _capped(2)
    tg = {"a": dict(zip("01234", [.1, .1, .1, .1, .6])), "b": dict(zip("01234", [.6, .1, .1, .1, .1]))}
    x, r = _run(d, tg, 500, max_weight=2)
    assert r["status"] == 6
    assert r["iterations"] <= 40
    assert r["best_error"] <= .1838218 * (1 + 1e-3)
    assert x.max() <= 2


_TINY = {**{f"S5 {d}": ([d, 4/3, 4/3, 4/3], 1.3, [1.1, 1.3, .9, .7]) for d in (1e-40, 1e-100, 1e-300)},
         "GX": ([2, 2.0**-1074, 1, 1], 1.5, [1.5, .9, .5, 1.1]),
         **{f"TINY {e}": ([e, 2 * e, 2, 1], 1.5, [.9, 1.5, 1.1, .5]) for e in (1e-20, 1e-40, 1e-300)}}


@pytest.mark.parametrize("metric", ["max_err", "marginal_kl"])
@pytest.mark.parametrize("fx", _TINY)
def test_oris_lifts_a_tiny_capped_cell_to_its_solution_value(fx, metric):
    # GH1-F35 (leafblower-5gyp.37). A category that counts as empty before its mass is 0 delays TINY
    # beyond 60 iterations.
    d, cap, want = _TINY[fx]
    x, r = _run(pd.DataFrame({"a": ["a1", "a1", "a2", "a2"], "b": ["b1", "b2", "b1", "b2"]}),
                {"a": {"a1": .6, "a2": .4}, "b": {"b1": .5, "b2": .5}}, 60 if fx.startswith("TINY") else 5000, design_weights=np.array(d),
                max_weight=cap, convergence={"metric": metric, "rule": "threshold", "tol": 1e-9})
    assert r["status"] == 0
    assert np.abs(x - want).max() <= (1e-6 if metric == "max_err" else 1e-3)


def test_oris_reports_the_weight_change_of_its_last_sweep_when_its_proof_ends_the_sweeps():
    d = pd.DataFrame({"a": list("00100"), "b": list("01011"), "c": list("10010")})
    tg = {v: {"0": p, "1": 1 - p} for v, p in zip("abc", (.6, .2, .6))}
    late, last = (_run(d, tg, b, design_weights=np.array([.1, 2, 2, .1, 2]), max_weight=2,
                       convergence={"metric": "marginal_kl", "absolute": 1e-8})[1]["l1_weight_change"] for b in (30, 2))
    np.testing.assert_allclose(late, last, rtol=1e-12)
