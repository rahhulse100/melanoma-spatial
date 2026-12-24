"""Independent recomputation of the manuscript's numerical claims.

Each function here derives a value from the lowest-level table that ships with
the repository, using arithmetic written for this module rather than reused from
the analysis pipeline. The verifier compares what these functions return against
the value parsed out of the manuscript itself, so a claim passes only when two
separate routes agree. Nothing here reads the manuscript, and nothing here reads
the historical cross-check file.

A function raises MissingInput when the table it needs is not present. The
verifier turns that into BLOCKED with the path named, never into a pass.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd

from cohort import (analysed, boot_ci, group_means, groups, load_map,
                    min_attainable_p, signed_rank, summarise)


class MissingInput(Exception):
    """A required input table is absent. Reported as BLOCKED, never as a pass."""


def _read(root: pathlib.Path, rel: str) -> pd.DataFrame:
    p = pathlib.Path(root) / rel
    if not p.exists():
        raise MissingInput(str(p))
    return pd.read_csv(p)


def _gap_table(root) -> pd.DataFrame:
    """Per-section myeloid-minus-state Moran's I, joined to the canonical map."""
    a = _read(root, "release/tables/asym/asym_table.csv")
    for col in ("section_id", "morans_I_state", "morans_I_myeloid"):
        if col not in a.columns:
            raise MissingInput(f"asym_table.csv lacks {col}")
    a = a[["section_id", "morans_I_state", "morans_I_myeloid", "tissue_site"]].copy()
    a["dI"] = a.morans_I_myeloid - a.morans_I_state
    return a


def _group_values(root, grouping="primary", site=None) -> pd.Series:
    a = _gap_table(root)
    if site is not None:
        a = a[a.tissue_site == site]
    return group_means(a, "dI", grouping=grouping)


# ---------------------------------------------------------------- cohort shape

def n_candidate_sections(root): return len(load_map())
def n_analysed_sections(root): return len(analysed())
def n_groups_primary(root): return int(groups(analysed(), "primary").nunique())
def n_groups_separate(root): return int(groups(analysed(), "separate").nunique())
def n_groups_exclude(root): return int(groups(analysed(), "exclude").nunique())
def n_studies(root): return int(analysed().study.nunique())


def n_sections_per_series(root):
    s = analysed().groupby("study").size()
    return {k: int(v) for k, v in s.items()}


def n_groups_per_series(root):
    s = analysed().groupby("study").group_primary.nunique()
    return {k: int(v) for k, v in s.items()}


def n_repeated_groups_confirmed(root):
    """Groups with more than one section, excluding the unresolved pooled pair."""
    a = analysed()
    a = a[a.linkage_status != "pooled_unresolved"]
    vc = a.group_primary.value_counts()
    return int((vc > 1).sum())


def n_repeated_groups_all(root):
    vc = analysed().group_primary.value_counts()
    return int((vc > 1).sum())


def n_sections_cns(root): return int((analysed().tissue_site_analysis == "CNS").sum())
def n_sections_noncns(root): return int((analysed().tissue_site_analysis == "nonCNS").sum())
def n_sections_site_assumed(root): return int(analysed().site_assumed.sum())


# ------------------------------------------------------------- primary results

def sections_positive(root):
    a = _gap_table(root)
    return int((a.dI > 0).sum())


def median_moran_myeloid(root): return float(_gap_table(root).morans_I_myeloid.median())
def median_moran_state(root): return float(_gap_table(root).morans_I_state.median())


def primary_positive(root): return summarise(_group_values(root))["positive"]
def primary_n(root): return summarise(_group_values(root))["n"]
def primary_mean(root): return summarise(_group_values(root))["mean"]
def primary_p(root): return summarise(_group_values(root))["p"]


def separate_positive(root): return summarise(_group_values(root, "separate"))["positive"]
def separate_n(root): return summarise(_group_values(root, "separate"))["n"]
def separate_p(root): return summarise(_group_values(root, "separate"))["p"]


def exclude_positive(root): return summarise(_group_values(root, "exclude"))["positive"]
def exclude_n(root): return summarise(_group_values(root, "exclude"))["n"]
def exclude_p(root): return summarise(_group_values(root, "exclude"))["p"]


# ------------------------------------------------------------------- site strata

def noncns_positive(root): return summarise(_group_values(root, site="nonCNS"))["positive"]
def noncns_n(root): return summarise(_group_values(root, site="nonCNS"))["n"]
def noncns_mean(root): return summarise(_group_values(root, site="nonCNS"))["mean"]
def noncns_p(root): return summarise(_group_values(root, site="nonCNS"))["p"]
def noncns_ci_lo(root): return boot_ci(_group_values(root, site="nonCNS"))[0]
def noncns_ci_hi(root): return boot_ci(_group_values(root, site="nonCNS"))[1]

def cns_n(root): return summarise(_group_values(root, site="CNS"))["n"]
def cns_mean(root): return summarise(_group_values(root, site="CNS"))["mean"]


# ---------------------------------------------------------- leave-one-out family

def _omit_study(root, study):
    a = _gap_table(root).merge(
        analysed()[["accession", "study"]], left_on="section_id", right_on="accession")
    return group_means(a[a.study != study].drop(columns=["accession", "study"]), "dI")


def omit_largest_n(root): return summarise(_omit_study(root, "GSE320041"))["n"]
def omit_largest_positive(root): return summarise(_omit_study(root, "GSE320041"))["positive"]
def omit_largest_mean(root): return summarise(_omit_study(root, "GSE320041"))["mean"]
def omit_largest_p(root): return summarise(_omit_study(root, "GSE320041"))["p"]
def omit_largest_ci_lo(root): return boot_ci(_omit_study(root, "GSE320041"))[0]
def omit_largest_ci_hi(root): return boot_ci(_omit_study(root, "GSE320041"))[1]
def omit_largest_min_p(root): return min_attainable_p(omit_largest_n(root))

def omit_gse250636_p(root): return summarise(_omit_study(root, "GSE250636"))["p"]
def omit_gse271422_p(root): return summarise(_omit_study(root, "GSE271422"))["p"]
def omit_gse316760_p(root): return summarise(_omit_study(root, "GSE316760"))["p"]


def leave_one_group_out(root) -> pd.DataFrame:
    """All leave-one-group-out runs under the primary grouping."""
    a = _gap_table(root)
    joined = a.merge(analysed()[["accession", "group_primary"]],
                     left_on="section_id", right_on="accession", validate="1:1")
    rows = []
    for g in sorted(joined.group_primary.unique()):
        sub = joined[joined.group_primary != g]
        vals = sub.groupby("group_primary").dI.mean()
        s = summarise(vals)
        rows.append({"omitted": g, **s})
    return pd.DataFrame(rows)


def logo_n_runs(root): return int(len(leave_one_group_out(root)))
def logo_worst_p(root): return float(leave_one_group_out(root).p.max())
def logo_all_positive_direction(root):
    return bool((leave_one_group_out(root)["mean"] > 0).all())


# ----------------------------------------------------------------- null testing

def _grid(root):
    g = _read(root, "liu-revision/2026-12-24/enum_grid_table_corrected.csv")
    keep = ["pham_r2", "zscore_r2", "zscore_q50"]
    g = g[g.variant.isin(keep)]
    return g[np.isfinite(g.rho_state_nbmyeloid)]


def n_section_tests(root): return int(len(_grid(root)))
def naive_rejections(root): return int((_grid(root).p_naive < 0.05).sum())
def torus_rejections(root): return int((_grid(root).p_torus_shift < 0.05).sum())


def undefined_rho_has_no_p(root):
    """Rows with an undefined observed statistic must carry a missing p."""
    g = _read(root, "liu-revision/2026-12-24/enum_grid_table_corrected.csv")
    bad = g[~np.isfinite(g.rho_state_nbmyeloid) & np.isfinite(g.p_torus_shift)]
    return int(len(bad))


# -------------------------------------------------------------- transfer cohort

def _transfer(root): return _read(root, "liu-revision/2026-12-24/gse300445_transfer.csv")
def transfer_n(root): return int(len(_transfer(root)))
def transfer_positive(root): return int((_transfer(root).gap > 0).sum())
def transfer_mean(root): return float(_transfer(root).gap.mean())
def transfer_p(root): return signed_rank(_transfer(root).gap.values)
def transfer_min_p(root): return min_attainable_p(transfer_n(root))


# ------------------------------------------------------- cellular attribution

_PLOT_CLS = ["CAF", "Macrophage", "Endothelial", "Malignant"]
_MAP_NEW = {"CAF": "CAF", "Macrophage": "Macrophage", "Endo.": "Endothelial", "Mal": "Malignant"}


def _attrib_new(root):
    n = _read(root, "release/tables/attrib/new_cohort_lineage.csv")
    n = n.assign(cls=n.cls.map(_MAP_NEW)).dropna(subset=["cls"])
    return n.groupby(["gene", "cls"]).det.mean()


def _attrib_old(root):
    t = _read(root, "release/tables/attrib/lineage_by_donor.csv")
    return t.groupby(["gene", "cls"]).det_frac.mean()


def vcan_new_endothelial(root): return float(_attrib_new(root).loc[("VCAN", "Endothelial")])
def vcan_new_malignant(root): return float(_attrib_new(root).loc[("VCAN", "Malignant")])


def malignant_lowest_everywhere(root):
    """True only if malignant is the lowest plotted class for both genes in both references."""
    for series in (_attrib_old(root), _attrib_new(root)):
        for gene in ("VCAN", "THBS1"):
            s = series.loc[gene].reindex(_PLOT_CLS).dropna()
            if s.idxmin() != "Malignant":
                return False
    return True
