"""Data, methods and error measures that more than one test module uses. No tests here; the wheel leaves
out every test_*.py. The R twin is tests/testthat/helper-gh1-fixtures.R."""
import numpy as np
import pandas as pd

# RK_ALG_*: auto and every method.
ALG = {"auto": 0, "oris": 1, "raking": 3, "sinkhorn": 4, "chebyshev": 5, "greg": 6,
       "greenkhorn": 9, "logit": 10, "newton_kl": 11}
METHODS = [m for m in ALG if m != "auto"]


def solver_kl(T, S):
    """KL of one margin in the solver's form (kl_bin, src/calib_dispatch.hpp), the one Python
    copy: t * (x - log(1 + x)) for T > 0, t = T + 1e-10, x = (S - T) / t; S for T = 0. The
    Taylor series near x = 0 has no cancellation."""
    t = T + 1e-10
    x = (S - T) / t
    h = np.where(np.abs(x) < 1e-3, x**2 * (1/2 - x * (1/3 - x * (1/4 - x / 5))),
                 x - np.log((S + 1e-10) / t))
    return float(np.sum(np.where(T > 0, t * h, S)))


def solver_mkl(w, G, T):
    """marginal_kl in the solver's form (compute_cell_metrics); every row has a category."""
    return sum(solver_kl(t, np.bincount(g, w, len(t)) / w.sum()) for g, t in zip(G, T))


def score_slack(n, K):
    return 8 * K * (n + 4) * 2.0**-53


def gen_small(n=20000, R=8, seed=1003, sk=1.5, pz=0.10):
    """Survey-like margins with no capped solution at cap 4 (helper-gh1-fixtures.R)."""
    rng = np.random.default_rng(seed)
    g = np.meshgrid(np.arange(1, R + 1), np.arange(1, 4), np.arange(1, 7), np.arange(1, 3),
                    np.arange(1, 6), indexing="ij")
    reg, wt, age, gen, edu = (a.ravel(order="F") for a in g)
    J = pd.DataFrame({"reg": reg, "wt": wt, "age": age, "gen": gen, "edu": edu}).astype(str)
    pop = np.exp(rng.normal(0, .8, len(J))) * (1 + reg / R)
    k4 = J.reg + "_" + J.wt + "_" + J.age + "_" + J.gen
    u4 = k4.unique()
    pop[k4.isin(rng.choice(u4, round(pz * len(u4)), replace=False)).to_numpy()] = 0
    pop /= pop.sum()
    q = np.exp(rng.normal(0, sk, len(J))) * (pop + .3 / len(J))
    q /= q.sum()
    J["m_rwag"] = k4
    J["m_reg_edu_gen"] = J.reg + "_" + J.edu + "_" + J.gen
    J["m_age_edu"] = J.age + "_" + J.edu
    d = J.iloc[rng.choice(len(J), n, replace=True, p=q)].reset_index(drop=True)
    tg = {}
    for v in J.columns:
        s = pd.Series(pop).groupby(J[v].to_numpy()).sum()
        tg[v] = {c: float(s[c]) for c in sorted(d[v].unique())}
    G = [pd.Categorical(d[v], categories=list(tg[v])).codes for v in tg]
    return d, tg, G, [np.array(list(t.values())) for t in tg.values()]


def cr_d5():
    rng, n = np.random.default_rng(11), 500
    G = [rng.choice(len(p), n, p=p).astype(np.int32) for p in ([.85, .10, .05], [.75, .25], [.6, .4])]
    return n, G, [np.array([.34, .33, .33]), np.array([.5, .5]), np.array([.5, .5])]


def max_err(w, df, tg):
    """The largest gap between a share of w and its target, over the labels of the data frame."""
    w = np.asarray(w, dtype=float)
    return max(abs(w[df[v].astype(str).to_numpy() == c].sum() / w.sum() - t)
               for v, cats in tg.items() for c, t in cats.items())


def problem(cols, targets, d=None):
    return (pd.DataFrame({k: pd.Categorical([str(v) for v in c]) for k, c in cols.items()}),
            targets, d)


def unmet_p():
    """Infeasible: category t of b occurs only with p."""
    i = np.arange(60)
    return problem({"a": np.where(i % 10 < 6, "p", np.where(i % 10 < 9, "q", "r")),
                 "b": np.where(i % 5 == 0, "t", "s")},
                {"a": {"p": .3, "q": .4, "r": .3}, "b": {"s": .5, "t": .5}},
                0.5 + ((7 * i) % 11) / 4)


def unmet_g():
    return problem({"a": ["1"] * 50 + ["2"] * 50, "b": ["x"] * 50 + ["y"] * 50},
                {"a": {"1": .5, "2": .5}, "b": {"x": .8, "y": .2}})


def unmet_r20():
    j = np.arange(20)
    return problem({"a": j % 5, "b": j // 5},
                {"a": {"0": .6, "1": .1, "2": .1, "3": .1, "4": .1},
                 "b": {str(k): .25 for k in range(4)}})


def capped(cap):
    """gh1_gen_capped() in helper-gh1-fixtures.R: w is the closest vector for its own shares."""
    z = np.arange(400)
    g = {"a": z // 80, "b": (z + 37 * (z % 3)) % 400 // 80, "c": (z + 61 * (z % 2)) % 400 // 100}
    w = np.exp(np.array([0, .8, -.5, 1.1, -.9])[g["a"]] + np.array([.6, -.7, .9, -.3, 0])[g["b"]]
               + np.array([-.4, .7, 0, .5])[g["c"]])
    for _ in range(200):
        w = np.minimum(w / w.mean(), cap)
    w /= w.mean()
    tg = {k: {str(j): w[v == j].sum() / w.sum() for j in range(v.max() + 1)} for k, v in g.items()}
    return problem(g, tg), w, w.max() * (1 + 1e-7)
