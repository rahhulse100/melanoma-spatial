"""Canonical cohort map and the group-level statistics built on it.

Every production script and the manuscript verifier load the section map through
this module, so there is exactly one definition of which section belongs to which
analytical group. The map itself is data/section_map_v2.csv.

Three groupings are defined and are not interchangeable:

  primary   19 groups. The two GSE316760 sections are pooled because their donor
            linkage is unresolved. Pooling limits potential pseudoreplication; it
            does not assert that mel2 and mel3 are one known person.
  separate  20 groups. The same sections kept apart. Sensitivity only.
  exclude   18 groups. GSE316760 dropped entirely. Sensitivity only.

The primary grouping is the one the manuscript reports. The other two exist so a
reader can see what the choice costs, and are labelled as sensitivities wherever
they appear.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

REPO = pathlib.Path(__file__).resolve().parent.parent
MAP_PATH = REPO / "data" / "section_map_v2.csv"
MAP_VERSION = "v2-2026-12-24"

N_CANDIDATE_SECTIONS = 31
N_ANALYSED_SECTIONS = 29
N_GROUPS = {"primary": 19, "separate": 20, "exclude": 18}

# Donor bootstrap settings, fixed so intervals are reproducible.
BOOT_SEED = 20261223
BOOT_B = 20_000


def load_map(path: pathlib.Path | str | None = None) -> pd.DataFrame:
    """Return the canonical section map, with structural assertions."""
    df = pd.read_csv(path or MAP_PATH)

    if df.accession.duplicated().any():
        dup = sorted(df.accession[df.accession.duplicated()])
        raise ValueError(f"section map has duplicate accessions: {dup}")
    if len(df) != N_CANDIDATE_SECTIONS:
        raise ValueError(f"expected {N_CANDIDATE_SECTIONS} candidate sections, got {len(df)}")
    if (df.map_version != MAP_VERSION).any():
        raise ValueError("section map rows disagree on map_version")

    analysed = df[df.inclusion_status == "analysed"]
    if len(analysed) != N_ANALYSED_SECTIONS:
        raise ValueError(f"expected {N_ANALYSED_SECTIONS} analysed sections, got {len(analysed)}")
    excluded = df[df.inclusion_status != "analysed"]
    if (excluded.exclusion_reason.fillna("").str.len() == 0).any():
        raise ValueError("every excluded section needs an exclusion_reason")

    for name, n in N_GROUPS.items():
        if groups(analysed, name).nunique() != n:
            got = groups(analysed, name).nunique()
            raise ValueError(f"grouping {name!r} should give {n} groups, got {got}")
    return df


def analysed(df: pd.DataFrame | None = None) -> pd.DataFrame:
    df = load_map() if df is None else df
    return df[df.inclusion_status == "analysed"].copy()


def groups(df: pd.DataFrame, grouping: str = "primary") -> pd.Series:
    """Group label per row for one of the three groupings."""
    if grouping == "primary":
        return df.group_primary
    if grouping == "separate":
        return df.group_separate
    if grouping == "exclude":
        return df.group_primary.where(df.study != "GSE316760")
    raise ValueError(f"unknown grouping {grouping!r}; use primary, separate or exclude")


def attach(values: pd.DataFrame, key: str = "section_id",
           grouping: str = "primary", df: pd.DataFrame | None = None) -> pd.DataFrame:
    """Join per-section values onto the map, asserting the join does not multiply rows."""
    m = analysed(df)
    before = len(values)
    out = values.merge(m, left_on=key, right_on="accession", how="inner", validate="1:1")
    if len(out) != before:
        missing = sorted(set(values[key]) - set(m.accession))
        raise ValueError(f"join changed row count {before} -> {len(out)}; unmatched: {missing}")
    out["group"] = groups(out, grouping)
    return out.dropna(subset=["group"])


def group_means(values: pd.DataFrame, column: str, key: str = "section_id",
                grouping: str = "primary", df: pd.DataFrame | None = None) -> pd.Series:
    """One equally weighted value per group: section values averaged within group."""
    joined = attach(values, key=key, grouping=grouping, df=df)
    return joined.groupby("group")[column].mean().sort_index()


def signed_rank(x) -> float:
    """Two-sided exact Wilcoxon signed-rank p-value.

    Exact throughout: these samples are small enough that the normal
    approximation would differ materially from the attainable p-values.
    """
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        return float("nan")
    try:
        return float(wilcoxon(x, method="exact").pvalue)
    except TypeError:  # scipy < 1.9 spelled it mode=
        return float(wilcoxon(x, mode="exact").pvalue)


def min_attainable_p(n: int) -> float:
    """Smallest two-sided exact signed-rank p at n pairs, no zeros or ties."""
    return 2.0 / (2 ** n) if n > 0 else float("nan")


def boot_ci(x, seed: int = BOOT_SEED, b: int = BOOT_B, level: float = 95.0):
    """Percentile bootstrap interval for the mean, resampling whole groups."""
    x = np.asarray(x, dtype=float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(x, (b, len(x)), replace=True).mean(axis=1)
    lo = (100.0 - level) / 2.0
    return float(np.percentile(draws, lo)), float(np.percentile(draws, 100.0 - lo))


def summarise(x) -> dict:
    """n, positive count, mean and exact two-sided signed-rank p for group values."""
    x = np.asarray(x, dtype=float)
    return {
        "n": int(len(x)),
        "positive": int((x > 0).sum()),
        "mean": float(x.mean()) if len(x) else float("nan"),
        "p": signed_rank(x),
    }
