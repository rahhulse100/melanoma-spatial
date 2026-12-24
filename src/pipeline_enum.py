#!/usr/bin/env python3
"""Per-section measurements for the melanoma state/myeloid study.

Reads one row of a manifest, writes one CSV row of measurements.
No cross-section work happens here; pooling is done separately.
"""
import argparse, gzip, json, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sectionio import read_positions, grid_kind

# --- signatures -------------------------------------------------------------
# SEL selects tumour-enriched spots. MELD must stay disjoint from SEL so that
# the state axis is not measured on the variable used to select the spots.
SEL   = ["PMEL", "MLANA", "TYR", "DCT", "SOX10", "MITF"]
MELD  = ["TYRP1", "SLC45A2", "OCA2", "MLPH", "RAB27A", "GPNMB"]
DEDIF = ["AXL", "NGFR", "SOX9", "WNT5A", "LOXL2", "SERPINE1"]
MYEL  = ["CD68", "CD163", "C1QA", "C1QB", "AIF1", "LYZ", "TYROBP", "FCER1G"]
assert not (set(SEL) & set(MELD)), "MELD must be disjoint from SEL"

HEX = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]

def hex_neighbours(r, c, ring=1):
    if ring == 1:
        return [(r + dr, c + dc) for dr, dc in HEX]
    out = set()
    for dr, dc in HEX:
        for dr2, dc2 in HEX:
            p = (r + dr + dr2, c + dc + dc2)
            if p != (r, c):
                out.add(p)
    return sorted(out)

def morans_I(vals, coords):
    idx = {rc: n for n, rc in enumerate(coords)}
    dev = vals - np.nanmean(vals)
    num = 0.0; w = 0
    for rc, n in idx.items():
        for nb in hex_neighbours(*rc):
            j = idx.get(nb)
            if j is not None:
                num += dev[n] * dev[j]; w += 1
    den = np.nansum(dev ** 2)
    return (len(vals) / w) * (num / den) if w and den else np.nan

def torus_shift(vals, coords, drow, dcol):
    """Shift values on the lattice, preserving spatial structure of the field."""
    idx = {rc: n for n, rc in enumerate(coords)}
    rows = [r for r, _ in coords]; cols = [c for _, c in coords]
    R = max(rows) - min(rows) + 1; C = max(cols) - min(cols) + 1
    r0, c0 = min(rows), min(cols)
    out = np.full(len(vals), np.nan)
    for n, (r, c) in enumerate(coords):
        src = (r0 + (r - r0 + drow) % R, c0 + (c - c0 + dcol) % C)
        j = idx.get(src)
        if j is not None:
            out[n] = vals[j]
    return out

def zs(v):
    return (v - np.mean(v)) / (np.std(v) + 1e-9)

def load_section(h5, positions):
    a = sc.read_10x_h5(h5)
    a.var_names_make_unique()
    import scipy.sparse as sp
    X = a.X.tocsr() if not sp.isspmatrix_csr(a.X) else a.X
    ptr, ind = X.indptr, X.indices
    if not ((ptr[1:] >= ptr[:-1]).all() and (len(ind) == 0 or (0 <= ind.min() and ind.max() < a.n_vars))):
        raise ValueError("sparse matrix indices inconsistent with shape; refusing to use file")
    p = read_positions(positions)
    kind = grid_kind(p)
    if kind != "hex":
        raise ValueError(f"grid is {kind}, not standard Visium hex; needs separate handling")
    common = a.obs_names.intersection(p.index)
    if len(common) < 100:
        raise ValueError(f"only {len(common)} barcodes shared between matrix and positions")
    a = a[common].copy()
    a.obs = a.obs.join(p.loc[common, ["array_row", "array_col"]])
    return a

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


def run(section_id, cohort, h5, positions, n_perm, min_counts, min_genes, tumour_q, out):
    a = load_section(h5, positions)
    n_spots_raw = a.n_obs
    sc.pp.filter_cells(a, min_counts=min_counts)
    sc.pp.filter_cells(a, min_genes=min_genes)
    a.obs["total_counts"] = np.asarray(a.X.sum(1)).ravel()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)

    found = {}
    for nm, genes in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
        present = [g for g in genes if g in a.var_names]
        found[nm] = len(present)
        if not present:
            raise SystemExit(f"{section_id}: no genes found for signature {nm}")
        sc.tl.score_genes(a, present, score_name=nm)

    o = a.obs
    t = (o["sel"] > o["sel"].quantile(tumour_q)).values
    if t.sum() < 100:
        raise SystemExit(f"{section_id}: only {t.sum()} tumour spots, too few")

    axis = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
    myel_t = o.loc[t, "myel"].values
    coords = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))

    I_state = morans_I(axis, coords)
    I_myel = morans_I(myel_t, coords)

    # Permutation dispersion for each Moran's I. This is the spread of the
    # statistic under random reassignment, used as a weighting proxy only:
    # it is NOT the sampling variance of the estimate, and pool.py must say so.
    _rng0 = np.random.default_rng(1)
    null_state = np.array([morans_I(_rng0.permutation(axis), coords) for _ in range(99)])
    null_myel = np.array([morans_I(_rng0.permutation(myel_t), coords) for _ in range(99)])
    se_state_perm = float(np.std(null_state, ddof=1))
    se_myel_perm = float(np.std(null_myel, ddof=1))
    p_state_perm = float((np.sum(null_state >= I_state) + 1) / (len(null_state) + 1))
    p_myel_perm = float((np.sum(null_myel >= I_myel) + 1) / (len(null_myel) + 1))

    # neighbourhood myeloid content of each tumour spot, over all spots (ring 1+2)
    allc = {(int(r), int(c)): n for n, (r, c) in enumerate(zip(o["array_row"], o["array_col"]))}
    myel_all = o["myel"].values
    nb_myel = np.full(len(coords), np.nan)
    for k, rc in enumerate(coords):
        nbset = set(hex_neighbours(*rc, 1)) | set(hex_neighbours(*rc, 2))
        vals = [myel_all[allc[nb]] for nb in nbset if nb in allc]
        if vals:
            nb_myel[k] = float(np.mean(vals))
    ok = ~np.isnan(nb_myel)
    from scipy.stats import spearmanr
    rho, p_asymptotic = spearmanr(axis[ok], nb_myel[ok])

    # Genuine label-permutation comparator: shuffle the state axis freely,
    # destroying spatial structure. This is the test the Methods describe as
    # the naive comparator; p_asymptotic (scipy's t-approximation) is retained
    # alongside it so the two can be reported together.
    _rngp = np.random.default_rng(2)
    _permnull = np.array([spearmanr(_rngp.permutation(axis[ok]), nb_myel[ok]).statistic
                          for _ in range(n_perm)])
    p_naive_perm = float((np.sum(np.abs(_permnull) >= abs(rho)) + 1) / (n_perm + 1))
    se_rho_perm = float(np.std(_permnull, ddof=1))
    p_naive = p_asymptotic

    # autocorrelation-preserving null: every admissible torus shift of the state
    # field. Enumerating rather than sampling makes n_null a deterministic
    # property of the mask, so a section with a low overlap pass rate is not
    # starved of null draws by the luck of the draw.
    rows = [r for r, _ in coords]; cols = [c for _, c in coords]
    R = max(rows) - min(rows) + 1; C = max(cols) - min(cols) + 1
    cand = [(dr, dc) for dr in range(R) for dc in range(C)
            if (dr + dc) % 2 == 0 and not (dr == 0 and dc == 0)]
    n_cand_total = len(cand)
    if len(cand) > 4000:                      # bound the runtime, still deterministic
        step = len(cand) / 4000.0
        cand = [cand[int(i * step)] for i in range(4000)]
    null = []
    for dr, dc in cand:
        sh = torus_shift(axis, coords, dr, dc)
        m = ok & ~np.isnan(sh)
        if m.sum() >= 50:
            null.append(spearmanr(sh[m], nb_myel[m]).statistic)
    null = np.array(null)
    p_shift, _n_valid, _n_dropped, _shift_reason = shift_pvalue(rho, null)

    row = dict(
        section_id=section_id, cohort=cohort,
        n_spots_raw=n_spots_raw, n_spots_qc=a.n_obs, n_tumour_spots=int(t.sum()),
        genes_sel=found["sel"], genes_meld=found["meld"], genes_dedif=found["dedif"], genes_myel=found["myel"],
        median_counts=float(np.median(o["total_counts"])),
        morans_I_state=I_state, morans_I_myeloid=I_myel,
        se_state_perm=se_state_perm, se_myeloid_perm=se_myel_perm,
        p_state_perm=p_state_perm, p_myeloid_perm=p_myel_perm,
        se_rho_shift=float(np.std(null, ddof=1)) if len(null) > 1 else float("nan"),
        n_spots_in_nb=int(ok.sum()),
        myeloid_over_state=(I_myel / I_state) if I_state else np.nan,
        rho_state_nbmyeloid=rho, p_naive=p_naive,
        p_asymptotic=p_asymptotic, p_naive_perm=p_naive_perm, se_rho_perm=se_rho_perm,
        p_torus_shift=p_shift, n_null=len(null),
        n_shift_candidates=n_cand_total, n_shift_evaluated=len(cand),
        tumour_q=tumour_q, min_counts=min_counts, min_genes=min_genes,
    )
    pd.DataFrame([row]).to_csv(out, index=False)
    print(json.dumps({k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in row.items()}, default=str))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--section-id", required=True); ap.add_argument("--cohort", required=True)
    ap.add_argument("--h5", required=True); ap.add_argument("--positions", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-perm", type=int, default=199)
    ap.add_argument("--min-counts", type=int, default=500)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--tumour-q", type=float, default=0.60)
    A = ap.parse_args()
    try:
        run(A.section_id, A.cohort, A.h5, A.positions, A.n_perm, A.min_counts,
            A.min_genes, A.tumour_q, A.out)
    except Exception as exc:
        import csv as _csv, traceback
        os.makedirs(os.path.dirname(A.out) or ".", exist_ok=True)
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh)
            w.writerow(["section_id", "cohort", "status", "reason"])
            w.writerow([A.section_id, A.cohort, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc()
        raise SystemExit(1)
