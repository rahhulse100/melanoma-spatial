"""The p-value rule for the enumerated torus-shift null.

This lives on its own, and imports nothing but numpy, for two reasons. It was
duplicated verbatim in pipeline_enum.py and pipeline2_enum.py, so a fix had to
be made twice and could silently be made in only one. And its regression tests
previously had to import the whole pipeline, pulling in scanpy, which made the
cheap check expensive and tied a pure function's tests to a heavy environment.

Behaviour is unchanged from the copies it replaces.
"""

import numpy as np


def shift_pvalue(rho, null):
    """Two-sided p from an enumerated shift null.

    Two failure modes are handled explicitly because both otherwise produce a
    confidently small p from no evidence:
      * a non-finite observed statistic (constant or empty field): every
        comparison against NaN is False, so the count collapses to 0 and the
        p-value to 1/(n+1).  Return missing instead, with a reason.
      * non-finite draws inside the null: they never satisfy the >= test but
        were counted in the denominator, biasing p downward.  Drop them and
        report how many were lost.
    Returns (p, n_valid, n_dropped, reason).
    """
    null = np.asarray(null, dtype=float)
    n_dropped = int(np.sum(~np.isfinite(null)))
    null = null[np.isfinite(null)]
    if not np.isfinite(rho):
        return np.nan, int(len(null)), n_dropped, "observed statistic undefined"
    if len(null) == 0:
        return np.nan, 0, n_dropped, "no valid shifted statistics"
    p = float((np.sum(np.abs(null) >= abs(rho)) + 1) / (len(null) + 1))
    return p, int(len(null)), n_dropped, ""
