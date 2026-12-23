"""Henry & Valliant (2015) calibration design effect — Python wrapper.

All computation lives in the C++17 core (src/design_effect.cpp).
This module marshals pandas/numpy data into the C ABI shape and returns a float.

Henry, K.A. & Valliant, R. (2015). A design effect measure for calibration
weighting in single-stage samples. Survey Methodology, 41(2), 315-331.
Statistics Canada Catalogue No. 12-001-X. Equation 3.5.
"""

from __future__ import annotations

from typing import Mapping, Optional, TYPE_CHECKING

import numpy as np

from ._harvest import _level_ids
from ._leafblower import _design_effect as _c_design_effect

if TYPE_CHECKING:  # annotation-only; runtime pandas import is lazy (see design_effect body)
    import pandas as pd


def design_effect(
    weights: np.ndarray,
    outcome: Optional[np.ndarray] = None,
    data: Optional[pd.DataFrame] = None,
    target: Optional[Mapping[str, Mapping[str, float]]] = None,
) -> float:
    """Kish (1965) or Henry & Valliant (2015) Eq 3.5 design effect.

    Parameters mirror the R wrapper. See:
    - Kish, L. (1965). Survey Sampling. Wiley.
    - Henry, K.A. & Valliant, R. (2015). A design effect measure for
      calibration weighting in single-stage samples. Survey Methodology,
      41(2), 315-331. Statistics Canada Catalogue No. 12-001-X. Eq 3.5.

    The fit is weighted least squares on the span of all margin indicators, with the
    same weights as both variances. That span contains the constant, so deff_H <=
    deff_K(w). This bound comes from the fit, not from Eq 3.5. Returns deff_K(w) when
    ``target`` is empty or the outcome is constant on the rows with positive weight.
    Collinear and nested margins need no special treatment.

    ``weights`` must be finite, without NA, each >= 0, with a positive sum; a
    negative weight raises ValueError (checked by the C++ core).

    All numerical computation is in C++17; R + Python wrappers produce
    byte-identical output by construction.
    """
    # 5ye4.18: reject non-numeric weights BEFORE coercion, mirroring R's is.numeric()
    # (design_effect.R:39). np.ascontiguousarray(..., float64) would otherwise silently
    # parse a numeric string like "1.5" → 1.5, diverging from R (which rejects
    # character/logical weights). np.number excludes bool, matching is.numeric(logical)
    # == FALSE, so no separate bool clause is needed.
    warr = np.asarray(weights)
    if not np.issubdtype(warr.dtype, np.number):
        raise ValueError("design_effect: weights must be a numeric vector")
    weights = np.ascontiguousarray(warr, dtype=np.float64)
    if outcome is None:
        return float(_c_design_effect(weights)["deff_K"])
    if data is None or target is None:
        raise ValueError("design_effect: 4-argument form requires both 'data' and 'target'")
    n = weights.shape[0]
    outcome = np.ascontiguousarray(outcome, dtype=np.float64)
    if outcome.shape[0] != n:
        raise ValueError(
            f"design_effect: outcome length ({outcome.shape[0]}) != len(weights) ({n})"
        )
    if data.shape[0] != n:
        raise ValueError(
            f"design_effect: nrow(data) ({data.shape[0]}) != len(weights) ({n})"
        )
    ids = _level_ids(data, target)
    for v, g in ids.items():
        if (g < 0).any():
            raise ValueError(f"design_effect: data[{v!r}] contains NA")
    res = _c_design_effect(weights, outcome, list(ids.values()), [len(t) for t in target.values()])
    return float(res["deff_H"])


def effective_sample_size(weights: np.ndarray) -> float:
    """Effective sample size = len(weights) / design_effect(weights).

    Kish (1965). Survey Sampling. Wiley.
    """
    return float(weights.shape[0] / design_effect(weights))
