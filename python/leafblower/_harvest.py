from __future__ import annotations
import warnings
import numpy as np
import pandas as pd
from typing import Dict, Optional

from ._leafblower import calibrate

_TARGET_SUM_TOL = 1e-6  # the tolerance of the core for targets summing to 1


_METRIC_MAP = {
    "max_err": 0, "mean_err": 1, "kl": 2, "chi2": 3,
    "grake_norm": 4, "l1_weight": 5, "marginal_kl": 6,
}
_RULE_MAP = {"threshold": 0, "improvement": 1, "plateau": 2}
_STOP_WHEN_MAP = {"any": 0, "all": 1}
_KNOWN_CONVERGENCE_KEYS = frozenset({
    "metric", "rule", "tol", "pct", "absolute", "improvement", "stop_when",
})
# Reverse-lookup arrays mirror CalibMetric/CalibRule enum order in leafblower.h
_METRIC_NAMES = ["max_err", "mean_err", "kl", "chi2", "grake_norm", "l1_weight", "marginal_kl"]
_RULE_NAMES   = ["threshold", "improvement", "plateau"]


def _text(x):
    """Text of a value. A whole float has no ".0": pandas stores integer codes as floats when the
    column has a missing value, and R prints them without it."""
    return str(int(x)) if isinstance(x, (float, np.floating)) and float(x).is_integer() else str(x)


def _level_ids(df, targets):
    """Per target variable: the 0-based category of every row (-1 for a missing value), matched by
    the text of the level. A value without a target is an error. The targets' values are not read."""
    out = {}
    for v, tgt in targets.items():
        if v not in df.columns:
            raise ValueError(f"leafblower: variable(s) not found in data: {v}")
        index = {_text(lv): j for j, lv in enumerate(tgt)}
        if len(index) < len(tgt):
            raise ValueError(f"leafblower: the target of variable '{v}' names a level twice")
        col = df[v]
        if col.dtype == object and pd.api.types.infer_dtype(col, skipna=True) != "string":
            # factorize would merge values that compare equal, such as 1 and True
            col = pd.Series([None if na else _text(x) for x, na in zip(col, pd.isna(col))], dtype=object)
        codes, values = pd.factorize(col)  # one text per distinct value, not per row; -1: missing
        values = pd.Series(values)
        text = [_text(x) if isinstance(x, (float, np.floating)) else s for x, s in zip(values, values.astype(str))]
        slot = np.array([index.get(x, -1) for x in text] + [-1], dtype=np.int32)
        ids = slot[codes]
        bad = int(((ids < 0) & (codes >= 0)).sum())
        if bad:
            raise ValueError(f"leafblower: variable '{v}': {bad} row(s) have a value without a target: "
                             + ", ".join([f"'{x}'" for x, j in zip(text, slot) if j < 0][:5]))
        out[v] = ids
    return out


def _margin_view(df, targets):
    """Per target variable: the category of every row (_level_ids), the levels and the targets."""
    margins = {}
    for v, ids in _level_ids(df, targets).items():
        t = np.array(list(targets[v].values()), dtype=np.float64)
        if not (np.all(t >= 0) and abs(t.sum() - 1.0) <= _TARGET_SUM_TOL):
            raise ValueError(f"leafblower: the target of variable '{v}' does not sum to 1 (within 1e-6) "
                             "or has a negative value")
        margins[v] = (ids, list(targets[v]), t)
    return margins


# Which categories of a margin are rare: a target below "target" or fewer rows than "obs".
_RARE = {"target": 0.01, "obs": 30}


def _rare(ids, t):
    """(flag, number of rows) per category."""
    counts = np.bincount(ids[ids >= 0], minlength=len(t))
    return (t < _RARE["target"]) | (counts < _RARE["obs"]), counts


def _collapse_rare(ids, levels, t):
    """auto_collapse: the rare categories become one category "__other__": the kept level of that
    name, or a new last one."""
    rare, _ = _rare(ids, t)
    if not rare.any():
        return ids, levels, t
    total = t[rare].sum()
    kept = [lv for lv, r in zip(levels, rare) if not r]
    t = t[~rare]
    if "__other__" not in kept:
        kept, t = kept + ["__other__"], np.append(t, 0.0)
    other = kept.index("__other__")
    t[other] += total
    slot = np.append(np.where(rare, other, np.cumsum(~rare) - 1), -1).astype(np.int32)
    return slot[ids], kept, t


def _pin_missing(margins, w):
    """add_na_proportion: the missing rows of a margin become one more category. Its target is
    their share of the design weights w, and the other targets share the rest."""
    if not np.all((w >= 0) & np.isfinite(w)):
        return margins  # the core reports these weights
    total = _pow2_sum(w)
    pinned = {}
    for v, (ids, levels, t) in margins.items():
        miss = ids < 0
        if miss.any():
            if not (w[~miss] > 0).any():
                raise ValueError(f"add_na_proportion: all observations are NA for margin '{v}', "
                                 "or have a design weight of 0")
            # Two sums, not 1 - share: a tiny share keeps its digits.
            t = np.append(t / t.sum() * _pow2_share(_pow2_sum(w[~miss]), total),
                          _pow2_share(_pow2_sum(w[miss]), total))
            ids = np.where(miss, len(levels), ids).astype(np.int32)
            levels = levels + [None]
        pinned[v] = (ids, levels, t)
    return pinned


def _compute_sparseness_diag(margins):
    """The rare categories (_rare) of each margin."""
    sparse_cats = {}
    for v, (ids, levels, t) in margins.items():
        rare, counts = _rare(ids, t)
        flagged = [{"level": lv, "T_kj": float(T_kj), "n_kj": int(n_kj)}
                   for lv, T_kj, n_kj, r in zip(levels, t, counts, rare) if r]
        if flagged:
            sparse_cats[v] = flagged
    return sparse_cats


def _parse_convergence(conv):
    """Derive pct_tol, absolute_tol, metric, rule, stop_when from convergence dict.

    Mirrors R's parse_convergence() logic exactly:
      - Default: improvement + tol=0.001
      - 'improvement' key: improvement rule, relative tolerance = its value
      - 'pct' key: l1_weight + plateau rule, relative tolerance = its value
      - 'absolute' key: absolute tolerance = its value; alone, the threshold rule
      - 'metric'/'rule' override the derived defaults; 'tol' sets the tolerance that the rule uses
      - no metric named (and no 'pct'): -1, the core picks the default of the method
    """
    if conv is None:
        conv = {}
    unknown = set(conv) - _KNOWN_CONVERGENCE_KEYS
    if unknown:
        raise ValueError(f"unknown convergence key(s): {', '.join(sorted(unknown))}")

    explicit_impr = "improvement" in conv
    explicit_pct  = "pct" in conv
    explicit_abs  = "absolute" in conv

    if explicit_impr and explicit_abs and "stop_when" not in conv:
        raise ValueError(
            "convergence: 'improvement' and 'absolute' cannot be combined without "
            "'stop_when'. Use stop_when='any' (fire on either) or 'all' (require both).")

    default_metric = "l1_weight" if explicit_pct and not explicit_impr else None
    default_rule = ("improvement" if explicit_impr else "plateau" if explicit_pct
                    else "threshold" if explicit_abs else "improvement")
    # absolute sets only the absolute tolerance, improvement and pct only the relative one
    pct_tol = (float(conv["improvement"]) if explicit_impr else float(conv["pct"]) if explicit_pct
               else 0.0 if explicit_abs else 0.001)
    absolute_tol = float(conv.get("absolute", 0.0))

    metric_str    = conv.get("metric", default_metric)
    rule_str      = conv.get("rule", default_rule)
    stop_when_str = conv.get("stop_when", "any")

    # a missing key leaves the choice to the core; an explicit None is an error
    if (metric_str is not None or "metric" in conv) and metric_str not in _METRIC_MAP:
        raise ValueError(f"metric must be one of {list(_METRIC_MAP)}")
    if rule_str not in _RULE_MAP:
        raise ValueError(f"rule must be one of {list(_RULE_MAP)}")
    if stop_when_str not in _STOP_WHEN_MAP:
        raise ValueError(f"stop_when must be 'any' or 'all'")

    # tol sets the one that the rule uses
    if "tol" in conv:
        tol = float(conv["tol"])
        if rule_str == "threshold":
            pct_tol, absolute_tol = 0.0, tol
        else:
            pct_tol = tol

    # CR-F9b (5ye4.15): mirror R harvest.R:1021-1030 — the plateau rule's tol lives
    # in (0,1); enforce it on BOTH the explicit `tol` and the `pct` shorthand entry
    # paths (R applies the identical range check to each). Without this Python
    # silently accepted convergence={'pct':5} / {'tol':5,'rule':'plateau'} that R rejects.
    # 5ye4.17: `not (0 < x < 1)` already rejects NaN/Inf (the chained compare is False),
    # so the accept/reject decision is parity with R. Use the identical canonical message
    # as the R bridge (harvest.R) — previously R threw base-R's "missing value where
    # TRUE/FALSE needed" on a NaN tol while Python raised a range message.
    if rule_str == "plateau":
        if "tol" in conv and not (0.0 < tol < 1.0):
            raise ValueError("convergence tol must be a finite value in (0,1) for rule='plateau'")
        if explicit_pct and not (0.0 < pct_tol < 1.0):
            raise ValueError("convergence pct must be a finite value in (0,1) for rule='plateau'")

    metric = -1 if metric_str is None else _METRIC_MAP[metric_str]
    return pct_tol, absolute_tol, metric, _RULE_MAP[rule_str], _STOP_WHEN_MAP[stop_when_str]


def _parse_target(target, target_map=None):
    """Mirror R parse_target(): convert DataFrame target to dict. No normalization."""
    if not isinstance(target, pd.DataFrame):
        return target  # already dict
    if target_map is not None:
        vcol = target_map["variable"]
        lcol = target_map["level"]
        pcol = target_map["proportion"]
    elif all(c in target.columns for c in ("variable", "level", "proportion")):
        vcol, lcol, pcol = "variable", "level", "proportion"
    elif target.shape[1] == 3:
        raise ValueError(
            "target DataFrame has 3 columns but no 'variable'/'level'/'proportion' names. "
            "Add column names or pass target_map=dict(variable=..., level=..., proportion=...).")
    else:
        raise ValueError(
            "Cannot determine variable/level/proportion columns in target DataFrame.")
    result = {}
    for v in target[vcol].unique():
        sub = target[target[vcol] == v]
        # CR-E13 (5ye4.13): a duplicated (variable, level) row is ambiguous input;
        # dict(zip(...)) would silently keep only the last. Reject in both R + Python.
        # Use pandas duplicated() (NaN==NaN, matching R's anyDuplicated) — a plain
        # set() would treat distinct np.nan objects as unique and miss NaN-level dups.
        dup_mask = sub[lcol].duplicated(keep=False)
        if dup_mask.any():
            dups = sorted(sub[lcol][dup_mask].unique(), key=str)
            raise ValueError(
                f"target for '{v}' has duplicate level(s): {dups}")
        result[v] = dict(zip(sub[lcol], sub[pcol]))
    return result


def harvest(
    data,
    targets: Dict[str, Dict[str, float]],
    min_weight: float = 0.0,
    max_weight: float = 5.0,
    method: str = "oris",
    verbose: int = 0,
    max_iterations: int = 500,
    start_weights: Optional[np.ndarray] = None,
    attach_weights: bool = True,
    weight_column: str = "weights",
    convergence: Optional[Dict] = None,
    bounds_mode: str = "cell",
    scheduler: str = "round_robin",
    accelerate: Optional[bool] = None,
    add_na_proportion: bool = False,
    auto_collapse: bool = False,
    collapse_vars=None,
    design_weights=None,
    target_map=None,
    ridge_lambda: float = 0.0,
    **_kwargs,  # every other name raises TypeError
):
    """
    Calibrate survey weights. Drop-in for R leafblower::harvest().

    Parameters
    ----------
    data : pd.DataFrame or dict of lists
    targets : dict of dicts, e.g. {"age": {"18-34": 0.3, "35+": 0.7}}. A target is a share of
        the weight of the rows without a missing value in that variable. The proportions of a
        variable must sum to 1 within 1e-6; they are divided by their sum. A value in the data
        without a target raises ValueError. Use a target of 0 for a level that should get no
        weight. When no weights within the bounds meet the targets, rows of such a level can still
        get weight, because this can fit the other targets better.
    min_weight : float, lower bound on weights (default 0 = no bound). Must be finite
        and >= 0; a negative value raises ValueError for every method.
    max_weight : float, upper bound on weights (default 5)
    method : str, one of "oris" (default), "raking", "sinkhorn",
        "chebyshev", "greg", "greenkhorn", "logit", "newton_kl"
    verbose : int, 0=silent, 1=progress, 2=debug
    max_iterations : int, largest number of steps of every method: sweeps, Newton steps or
        interior-point steps; the "oris" warm start of "chebyshev" counts toward it. A run
        that spends it without meeting its tolerance returns status 4 (default 500).
        "oris" with the metric "marginal_kl" lowers the margin KL further when its sweeps
        stall. The sweeps and this refinement each count from the sweep where the refinement
        starts. If no proof ends the sweeps, both can use the rest of max_iterations.
    start_weights : optional 1D float64 array of initial weights (any positive
        scale; the core scales them to sum n)
    attach_weights : if True, return DataFrame with weights column appended
    weight_column : name of the weights column (default "weights")
    convergence : dict controlling the stopping criterion. Keys:
        "metric" (str) — one of "max_err", "mean_err", "kl", "chi2",
            "grake_norm", "l1_weight", "marginal_kl". The default depends on the method:
            "marginal_kl" for "oris", "raking", "newton_kl", "sinkhorn" and "greenkhorn",
            "chi2" for "greg", "max_err" for "chebyshev" and "logit". "l1_weight" is the weight
            change of the solver from one step to the next; status 0 needs it below the
            tolerance. greg, chebyshev, greenkhorn and logit do not measure it, so
            "l1_weight" and "pct" raise ValueError for them.
            Every method returns the best candidate of this metric, so a
            larger max_iterations never returns a worse value. Exception: "oris" stops when
            it proves that no weights within the caps meet the targets, and can then return a
            margin KL up to about .1% higher.
        "rule" (str) — one of "improvement" (default), "threshold", "plateau".
            "improvement" and "plateau" do not end a run that misses its tolerance while its
            factors still move the weights toward the targets. They also end a run whose fit
            counts as exact: a value of "kl", "marginal_kl" or "chi2" below 1e-15, or of another
            metric below 2.2e-8. A lower "absolute" replaces this limit.
        "tol" (float) — tolerance value (default 0.001).
        "pct" (float) — shorthand: activates l1_weight + plateau rule.
        "absolute" (float) — shorthand: activates the threshold rule.
        "improvement" (float) — shorthand: activates the improvement rule.
            Both use the default metric of the method when "metric" is not named. "marginal_kl"
            grows with the square of the share errors: below the tolerance tol, a share can still
            miss its target by up to sqrt(tol / 2), for example .0007 with {"absolute": 1e-6}. For a
            limit on the share errors, use {"metric": "max_err", "absolute": 1e-6}.
        "stop_when" (str) — "any" (default) or "all".
        Unknown keys raise ValueError.
        A tolerance out of reach: "oris" and "sinkhorn" stop when the fit is flat and they can
        prove that no weights within the bounds meet the tolerance. The value of the metric can
        then be higher than after all of max_iterations. There is no such proof for "l1_weight".
        Note: method="chebyshev" minimizes the largest margin error. Many weights can share the
        smallest such error; it returns those with (nearly) the lowest margin KL. This choice is made
        at the error that the first part of the run reached: a slightly larger error can allow a much
        lower KL, and with missing values the choice is only a local minimum. There is no such choice
        when the tolerance is met, when max_iterations ends the first part, or with another metric.
        Its interior-point steps ignore "rule"; its "oris" warm start uses "rule" and "stop_when". "metric"
        selects which of its candidates it returns; the default is "max_err". With another
        metric this is often the "oris" warm start. The warm start takes up to 50 iterations,
        so a run with max_iterations of 50 or less returns the best weights of the warm start.
    bounds_mode : str, "cell" (default) or "unit". "cell": per-cell aggregate bounds —
                  the mean weight of every cell stays within [min_weight, max_weight]
                  and sum(weights) = n (a cell outside its bounds moves to the bound and
                  the other cells take up the difference); individual weights may fall
                  outside the bounds when base weights are skewed within a cell.
                  "unit": every single weight stays within the bounds and
                  sum(weights) = n. Methods that return the weights closest to the
                  design weights (all but "raking" and "chebyshev") then return the
                  closest ones under these bounds. They are farther from the design
                  weights than those of cell mode, where single weights can pass the cap.
                  Bounds whose cell box cannot hold a total of n stop
                  at entry with an infeasible status. A row with design
                  weight 0 stays at min_weight, so only rows with design weight above 0
                  count at max_weight in the cell box. In unit mode a problem
                  stops with an infeasible status at entry when the weights the box can
                  reach sum to less than n. The same stop applies in cell mode, where a cell whose rows all have design weight 0
                  counts at min_weight, not max_weight. A positive min_weight on such a
                  cell is infeasible.
    add_na_proportion : bool, default False: the rows with a missing value in a margin keep a
        weight, and their total share is free. True: their share is held at their share of the
        design weights, and the targets are met among the other rows. A margin with no row with
        a value raises ValueError. A level with the name "NA" is an ordinary level.
    auto_collapse : bool, default False. True: the rare categories (target below .01 or fewer than
        30 rows) of every target variable count as one category "__other__" in the fit. The
        returned column keeps its values.
    collapse_vars : name or list of names of target variables to collapse in this way, also
        without auto_collapse. None (default): all of them when auto_collapse is True.
    scheduler : order of the margins in a sweep of "raking": "round_robin" (default) or "greedy"
        (largest error first). With accelerate the order changes only between two extrapolations.
        "greedy" with any other method raises ValueError.
    accelerate : True, False or None (default: True for "raking", False for "greenkhorn").
        "raking": after two sweeps SQUAREM (Varadhan & Roland 2008) extrapolates the factors of the
        categories. The next sweep starts from there and counts only when it does not raise the margin
        KL. Each sweep uses one of max_iterations, also a sweep that does not count.
        False gives classical raking. It often needs two to three times as many sweeps when weights
        within the bounds meet the targets. When none do, it often stops sooner, but its margin KL is
        often slightly higher. The weights of the two forms can differ slightly. "greenkhorn": Anderson acceleration
        of the log factors. True with any other method raises ValueError.
    Returns
    -------
    pd.DataFrame (if attach_weights=True, diagnostics in .attrs) or a dict with
    "weights" (np.ndarray) and "result". result["status"]:
        0 = the convergence criterion is met on the returned weights;
        1 = numerical failure or rejected result (a log-space overflow of "oris"
            returns the best weights reached before it);
        4 = max_iterations spent before the criterion was met;
        5 = stopped early without progress, the metric misses its tolerance;
        6 = best reached ("oris"): stopped before max_iterations, the
            best weights reached miss the tolerance.
    Status 2 (infeasible) raises RuntimeError and 3 (bad argument) raises ValueError.
    result["convergence_used"]["convergence_reason"] names the status in words:
    "criterion" (0), "failed" (1), "budget" (4), "stall" (5), "best_reached" (6).
    Its "tol" is the tolerance that ended the run, or the one that the run misses. newton_kl,
    logit, chebyshev and greg test only the absolute tolerance (1e-6 when none is set).
    Its "objective" is for oris, raking, sinkhorn, greenkhorn and newton_kl the distance of the
    returned weights w from the design weights d, both with sum n: the sum of w log(w / d) - w + d
    over the rows with a design weight above 0, divided by n. No term is negative. Rows with design
    weight 0 add nothing: their distance has no finite value, and in unit mode they stay at min_weight
    in every solution. If all design weights are above 0, this is the Kullback-Leibler divergence.
    """
    # Removed autumn legacy params — raise TypeError with migration hint
    _REMOVED_PARAMS = {
        "select_params":  "use method= and scheduler= instead",
        "select_function": "not supported in leafblower; use method=",
        "error_function":  "not supported in leafblower",
        "adaptive_order":  "use method='raking', scheduler='greedy' instead",
        "enforce_mean":    "leafblower always enforces sum(w)=n; param removed",
    }
    for _p, _hint in _REMOVED_PARAMS.items():
        if _p in _kwargs:
            raise TypeError(f"harvest() got removed autumn param '{_p}': {_hint}")

    # CR-E4 (5ye4.4): reject any remaining unrecognized kwargs. The catch-all
    # **_kwargs previously swallowed typos (max_weigth=3.0, bounds_mod="unit")
    # silently, producing wrong results with no signal the argument was ignored.
    # Known forward-compat names are the _REMOVED_PARAMS above (raised already);
    # anything left is a caller mistake.
    if _kwargs:
        raise TypeError(
            f"harvest() got unexpected keyword argument(s): {sorted(_kwargs)}"
        )

    # design_weights: alias for start_weights (mirrors R harvest.R lines 332-338)
    if design_weights is not None:
        if start_weights is not None:
            warnings.warn(
                "leafblower: both design_weights and start_weights supplied; design_weights ignored",
                UserWarning, stacklevel=2)
        else:
            start_weights = design_weights

    # Parse convergence
    pct_tol, absolute_tol, metric, rule, stop_when = _parse_convergence(convergence)

    # Convert dict data to DataFrame; validate input type.
    if isinstance(data, dict):
        data = pd.DataFrame(data)
    elif not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pd.DataFrame or dict")

    n = len(data)
    if n == 0:  # mirror R harvest.R:420-421
        raise ValueError("leafblower: 'data' must be a non-empty data.frame")

    # Method mapping
    method_lc = method.lower()

    alg_map = {
        "oris": 1, "raking": 3,
        "sinkhorn": 4, "chebyshev": 5, "greg": 6,
        "greenkhorn": 9, "logit": 10, "newton_kl": 11,
    }  # "auto" (0) removed from Python user API; "grake" (7) removed; "lbfgsb" (2) and "oris_soft" (8) removed — enum gaps
    if method_lc not in alg_map:
        raise ValueError(f"method must be one of {sorted(alg_map)}; 'auto' is R-only and not supported in Python")
    alg_int = alg_map[method_lc]

    if bounds_mode not in ("cell", "unit"):
        raise ValueError(f"bounds_mode must be 'cell' or 'unit', got {bounds_mode!r}")
    _bounds_mode_int = {"cell": 0, "unit": 1}[bounds_mode]

    # scheduler: str → int
    _scheduler_map = {"round_robin": 0, "greedy": 1}
    if scheduler not in _scheduler_map:
        raise ValueError(f"scheduler must be 'round_robin' or 'greedy', got {scheduler!r}")
    _scheduler_int = _scheduler_map[scheduler]

    # CR-C15 (kxna.15): reject max_iterations < 1, mirroring R harvest.R. R's wrapper
    # already guards this; Python bypassed it, so max_iterations=0 collapsed the solver
    # loop to zero iterations and (for logit) returned all-zero weights with STALL — a
    # silently wrong result rather than an error.
    if not isinstance(max_iterations, (int, np.integer)) or max_iterations < 1:
        raise ValueError(
            f"max_iterations must be a positive integer; got: {max_iterations!r}"
        )
    if accelerate is not None and not isinstance(accelerate, (bool, np.bool_)):
        raise ValueError(f"accelerate must be True, False or None; got: {accelerate!r}")

    # Convert DataFrame target to dict (mirrors R parse_target())
    targets = _parse_target(targets, target_map)
    margins = _margin_view(data, targets)

    # 81bx: auto_collapse — merge rare categories into __other__.
    # CR-E5 (5ye4.5): runs AFTER dict→DataFrame coercion and _parse_target so
    # data[v].astype(str) and targets[v].items() operate on real DataFrame
    # columns / parsed dict-of-floats (was crashing on dict-data / DataFrame-targets).
    # CR-E7 (5ye4.7): bool(auto_collapse) — truthy 1 enables, 0/False/None disable
    # (was `is True`, which silently ignored auto_collapse=1).
    if isinstance(collapse_vars, str):
        collapse_vars = [collapse_vars]
    if bool(auto_collapse) or collapse_vars is not None:
        for v in targets if collapse_vars is None else collapse_vars:
            if v not in targets:
                warnings.warn(f"collapse_vars: no target margin named '{v}'; ignored", UserWarning, stacklevel=2)
                continue
            margins[v] = _collapse_rare(*margins[v])

    # Build initial weights
    if start_weights is not None:
        w = np.atleast_1d(np.ascontiguousarray(start_weights, dtype=np.float64))
        # CR-E10b (5ye4.14): a length-1 start_weights broadcasts to n (parity with R).
        # Value checks (finite, >= 0, one > 0) belong to validate_calibrate_inputs, the
        # scale to dispatch_solver (GH1-F16).
        if w.ndim != 1:
            raise ValueError("start_weights must be a 1-D array")
        if w.shape[0] == 1:
            w = np.full(n, w[0], dtype=np.float64)
        if w.shape[0] != n:
            raise ValueError(
                f"start_weights has length {w.shape[0]}, expected {n} "
                "(one per observation)"
            )
    else:
        w = np.ones(n, dtype=np.float64)

    # CR-E7 (5ye4.7): bool() -- 0/False/None disable the pin.
    if bool(add_na_proportion):
        margins = _pin_missing(margins, w)

    # c8w1: sparseness diagnostic (pre-solve)
    _sparse_diag = _compute_sparseness_diag(margins)
    if _sparse_diag:
        n_flagged = sum(len(v) for v in _sparse_diag.values())
        warnings.warn(
            f"leafblower: {n_flagged} sparse categories detected "
            f"(T_kj < {_RARE['target']:.0%} or n_kj < {_RARE['obs']}); see result['diagnostics']['sparseness']",
            UserWarning, stacklevel=2,
        )

    params = {
        "min_weight":     min_weight,
        "max_weight":     max_weight,
        "inner_max_iter": max_iterations,
        # legacy tol_abs: use absolute_tol when set, else fall back to 1e-6 for old C path
        "tol_abs":        absolute_tol if absolute_tol > 0.0 else 1e-6,
        "verbose":        verbose,
        "algorithm":      alg_int,
        "bounds_mode":    _bounds_mode_int,
        # Convergence config (WU-G)
        "pct_tol":        pct_tol,
        "absolute_tol":   absolute_tol,
        "metric":         metric,    # replaces criterion
        "rule":           rule,      # new
        "stop_when":      stop_when,
        # Scheduler (PY-1)
        "scheduler":             _scheduler_int,
        # SRAA (PY-2)
        "accelerate":            -1 if accelerate is None else int(accelerate),
        "ridge_lambda":          ridge_lambda,
    }
    log_fn = print if verbose > 0 else None

    _, weights_out, result_dict = calibrate(
        n, len(margins), w, [ids for ids, _, _ in margins.values()],
        [len(t) for _, _, t in margins.values()], [t for _, _, t in margins.values()], params, log_fn
    )

    # Build convergence_used nested dict from raw integer fields (WU-G).
    # Mirrors R's harvest.R WU-E2 block.
    def _safe_metric_name(idx):
        if 0 <= idx < len(_METRIC_NAMES):
            return _METRIC_NAMES[idx]
        raise RuntimeError(
            f"C bridge returned out-of-range metric id {idx} "
            f"(valid: 0..{len(_METRIC_NAMES)-1}). Check leafblower build version."
        )
    result_dict["convergence_used"] = {
        "metric":        _safe_metric_name(result_dict.get("convergence_metric", 0)),
        "rule":          _RULE_NAMES[result_dict.get("convergence_rule", 1)],
        "tol":           result_dict.get("convergence_tol", 0.001),
        "fired_at_iter": result_dict.get("convergence_iter", -1),
        "objective":         result_dict.get("convergence_solver_objective", float("inf")),
        "convergence_reason": {
            0: "criterion", 1: "failed", 4: "budget", 5: "stall", 6: "best_reached",
        }.get(result_dict["status"]),
    }

    if result_dict["status"] == 1:
        native = result_dict.get("message", "")
        warnings.warn(
            f"leafblower: {native}" if native.startswith(("chebyshev: numerical failure", "logit: numerical failure",
                                                   "non-finite weights:")) else
            f"leafblower: calibration did not converge (max_error={result_dict['max_error']:.2e})",
            UserWarning, stacklevel=2
        )
    if result_dict.get("n_bounds_violated", 0) > 0:
        warnings.warn(
            f"cell-mode bounds: {result_dict['n_bounds_violated']} weights fell outside "
            f"[{min_weight:.3f}, {max_weight:.3f}]. Consider bounds_mode='unit'.",
            UserWarning, stacklevel=2)
    if result_dict.get("n_bounds_clamped", 0) > 0:
        warnings.warn(
            f"unit-mode bounds: {result_dict['n_bounds_clamped']} weights clamped "
            f"to [{min_weight:.3f}, {max_weight:.3f}] during per-cell water-filling.",
            UserWarning, stacklevel=2)
    if result_dict["status"] == 2:
        # eb79.23: surface the solver's own message (naming the infeasible margin, e.g.
        # logit's structural pre-check), matching R harvest.R:645 and the status==3 branch
        # below. Fall back to a generic string only when the solver set no message (sinkhorn/
        # oris currently leave it empty on INFEAS — behavior unchanged for them).
        msg = result_dict.get("message") or ""
        raise RuntimeError(
            f"leafblower: {msg}" if msg else "leafblower: infeasible problem"
        )
    elif result_dict["status"] == 3:
        raise ValueError(f"leafblower: invalid arguments — {result_dict['message']}")
    e_final = result_dict.get("best_error", float("nan"))
    b_iter  = result_dict.get("best_iter", 0)
    iters   = result_dict.get("iterations", 0)
    mstr    = result_dict["convergence_used"]["metric"]
    if result_dict["status"] == 4:  # RK_ERR_BUDGET
        warnings.warn(
            f"leafblower: budget exhausted — {mstr}={e_final:.2e} "
            f"at {iters} iters; the convergence criterion is not met.",
            UserWarning, stacklevel=2)
    if result_dict["status"] == 5:  # RK_ERR_STALL
        warnings.warn(
            f"leafblower: stopped without progress at {iters} iterations; "
            f"{mstr}={e_final:.2e} misses the tolerance",
            UserWarning, stacklevel=2)
    if result_dict["status"] == 6:  # RK_ERR_BEST_REACHED (oris)
        warnings.warn(
            f"leafblower: oris best reached in {iters} iterations "
            f"(best at iteration {b_iter}); {mstr}={e_final:.2e} misses the tolerance",
            UserWarning, stacklevel=2)

    # Solver returns sum(weights) = n (enforced at exit by
    # lbw::finalize_weights_buf and checked by lbw::dispatch_solver, status 2 otherwise).
    # No wrapper-level
    # normalization — removing it preserves the bounds_mode="unit" strict-bounds
    # guarantee (oris's water-fill clamps are final; not re-pushed by post-scale).

    # NOTE: No post-normalization clamp to [min_weight, max_weight]. Clamping
    # here would break sum(weights * d) == target totals when per-cell mixing
    # parameters d are non-uniform: individual weights may legitimately exceed
    # per-cell bounds after expansion even when cell aggregates are in range.
    # The ORIS solver enforces bounds on the cell aggregate X[c], which
    # is the invariant that preserves calibration. See
    # tests/testthat/test-oris-nonuniform-d.R.

    # c8w1: attach sparseness diagnostics to result_dict
    result_dict["diagnostics"] = {
        "sparseness": {
            "sparse_categories":  _sparse_diag,
            "pct_bounds_clamped": (result_dict.get("n_bounds_clamped", 0) / n
                                   if n > 0 else 0.0),
            "thresholds": dict(_RARE),
        }
    }

    # weights_out is already a copy (contract from _bindings.cpp)
    if not attach_weights:
        weights_out_arr = np.asarray(weights_out, dtype=np.float64)
        # Expose result diagnostics even when attach_weights=False.
        # ndarray.attrs does not exist, so we must return a dict wrapper with
        # 'weights' key containing the array and 'result' key for diagnostics.
        # This preserves the contract: callers can access diagnostics via
        # result['result'] when attach_weights=False (same key as DataFrame.attrs).
        return {
            "weights": weights_out_arr,
            "result": result_dict,
        }

    out = data.copy()
    out[weight_column] = weights_out
    # Expose calibration diagnostics via DataFrame.attrs (PEP 526 / pandas 1.0+).
    out.attrs["result"] = result_dict
    out.attrs["iterations"] = result_dict["iterations"]
    return out


def _pow2_sum(w):
    """GH1-F16: sum(w) as (s, k) with sum(w) = s * 2**k. The rows are scaled by the exact
    power of two that puts max(w) in [0.5, 1), so no sum overflows. NaN, inf and an
    all-zero w pass through unscaled (k = 0)."""
    m = w.max(initial=0.0)
    if not np.isfinite(m) or m == 0.0:
        return w.sum(), 0
    k = int(np.frexp(m)[1])
    return np.ldexp(w, -k).sum(), k


def _pow2_share(a, e):
    """GH1-F16: share sum(a) / sum(e) of a subset a of e from two _pow2_sum pairs; each
    sum keeps its own scale, so a small share is not flushed against a large total."""
    return float(np.ldexp(a[0] / e[0], a[1] - e[1])) if e[0] > 0 else 0.0


def diagnose_weights(data, targets, weights):
    """
    Diagnose calibration quality (Python equivalent of R diagnose_weights()).

    Parameters
    ----------
    data : pd.DataFrame
    targets : dict of dicts, e.g. {"age": {"18-34": 0.3, "35+": 0.7}}
    weights : 1D array-like of calibrated weights, length len(data); each finite
        and >= 0

    Returns
    -------
    pd.DataFrame with columns:
        variable, level, prop_original, prop_weighted, target,
        error_original, error_weighted

    Notes
    -----
    All proportions of a variable are shares of the rows without a missing value in that
    variable, as in harvest(). The targets are divided by their sum. A value without a target
    raises ValueError.
    """
    weights = np.asarray(weights, dtype=float)
    if len(weights) != len(data):
        raise ValueError("weights length must equal len(data)")
    if not np.all((weights >= 0) & np.isfinite(weights)):
        raise ValueError("diagnose_weights: weights must be finite and non-negative")

    frames = []
    for v, (ids, levels, t) in _margin_view(data, targets).items():
        t = t / t.sum()
        total = _pow2_sum(weights[ids >= 0])
        # One stable sort of the rows by category; part 0 holds the missing ones.
        counts = np.bincount(ids + 1, minlength=len(t) + 1)
        parts = np.split(weights[np.argsort(ids, kind="stable")], np.cumsum(counts)[:-1])[1:]
        orig = counts[1:] / max(int(counts[1:].sum()), 1)
        wtd = np.array([_pow2_share(_pow2_sum(x), total) for x in parts])
        frames.append(pd.DataFrame({
            "variable": v, "level": levels, "prop_original": orig, "prop_weighted": wtd,
            "target": t, "error_original": orig - t, "error_weighted": wtd - t}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
