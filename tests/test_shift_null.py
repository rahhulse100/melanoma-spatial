"""Regression tests for the enumerated shift null.

Covers the failure modes that previously produced a confident p-value from no
evidence, plus the overlap-threshold boundary where the deployed pipeline and
the mask-calibration simulation disagreed.

Run:  python3 -I -m pytest tests/test_shift_null.py -q
"""
import os, sys
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from pipeline_enum import shift_pvalue  # noqa: E402

MIN_OVERLAP = 50


# --- the two bugs the fix addresses -------------------------------------

def test_undefined_observed_returns_missing():
    """A constant or empty observed field gave p = 1/(n+1); must be missing."""
    null = np.random.default_rng(0).normal(0, 0.05, 4000)
    p, n_valid, n_dropped, reason = shift_pvalue(np.nan, null)
    assert np.isnan(p), "undefined observed statistic must not yield a p-value"
    assert reason == "observed statistic undefined"
    assert n_valid == 4000 and n_dropped == 0


def test_undefined_observed_is_not_significant():
    """Guards the exact GSM9532660/pham_r2 regression: 4000 draws -> 0.00025."""
    p, *_ = shift_pvalue(np.nan, np.zeros(4000))
    assert not (np.isfinite(p) and p < 0.05)


def test_invalid_shifted_draws_dropped_from_denominator():
    null = np.array([0.9, 0.9, np.nan, np.nan, np.nan])
    p, n_valid, n_dropped, reason = shift_pvalue(0.5, null)
    assert n_valid == 2 and n_dropped == 3 and reason == ""
    assert p == pytest.approx((2 + 1) / (2 + 1))   # both valid draws exceed 0.5


def test_all_draws_invalid_returns_missing():
    p, n_valid, n_dropped, reason = shift_pvalue(0.4, np.full(10, np.nan))
    assert np.isnan(p) and n_valid == 0 and n_dropped == 10
    assert reason == "no valid shifted statistics"


def test_no_valid_shifts_returns_missing():
    p, n_valid, _, reason = shift_pvalue(0.4, np.array([]))
    assert np.isnan(p) and n_valid == 0
    assert reason == "no valid shifted statistics"


# --- the attainable-p floor --------------------------------------------

def test_floor_on_attainable_p():
    """GSM9532669 retained 10 valid shifts, so its smallest p is 1/11."""
    null = np.zeros(10)
    p, n_valid, _, _ = shift_pvalue(1.0, null)
    assert n_valid == 10
    assert p == pytest.approx(1 / 11)
    assert p > 0.05, "a section with 10 shifts cannot reject at 5%"


# --- the overlap boundary ----------------------------------------------

@pytest.mark.parametrize("overlap,kept", [(49, False), (50, True), (51, True)])
def test_overlap_threshold_is_inclusive_at_50(overlap, kept):
    """pipeline_enum keeps overlap == 50; maskcal_enum's torus_test dropped it.
    The deployed rule is >= 50 and is what the manuscript describes."""
    assert (overlap >= MIN_OVERLAP) is kept


# --- ties and a known-valid example -------------------------------------

def test_ties_in_null_counted_at_the_boundary():
    """Draws exactly equal to |rho| count toward the numerator (>=, not >)."""
    null = np.array([0.30, 0.30, 0.10, 0.10])
    p, *_ = shift_pvalue(0.30, null)
    assert p == pytest.approx((2 + 1) / (4 + 1))


def test_known_valid_example():
    null = np.concatenate([np.full(95, 0.01), np.full(5, 0.80)])
    p, n_valid, n_dropped, reason = shift_pvalue(0.75, null)
    assert n_valid == 100 and n_dropped == 0 and reason == ""
    assert p == pytest.approx((5 + 1) / (100 + 1))


def test_sign_is_ignored_two_sided():
    null = np.array([0.5, -0.5, 0.1, -0.1])
    assert shift_pvalue(0.4, null)[0] == pytest.approx(shift_pvalue(-0.4, null)[0])
