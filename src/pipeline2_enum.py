#!/usr/bin/env python3
"""Per-section measurements under several analysis variants.

Variant `pham` reproduces the published definitions as closely as the
publication states them; `zscore` is our own relative-axis definition.
NOTE: Pham's tumour-spot selection uses the Pozniak minimal-lineage-gene
signature at score > 4. That gene list is not in the paper text, so we
substitute our melanocytic lineage set and record substituted_mlg=True.
Their MITF state cutoff (>1.8 high, <1.5 low, between discarded) is used
exactly as published.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import HEX, SEL, MELD, DEDIF, MYEL, hex_neighbours, morans_I, torus_shift, zs, load_section

KERA = ["KRT1", "KRT10", "KRT14", "KRT5", "DSP", "KRT2"]   # positive control

# every position reachable in exactly three hex steps, centre excluded,
# matching how hex_neighbours() builds its 2-step set
_OFF3 = sorted({(dr + dr2 + dr3, dc + dc2 + dc3)
                for dr, dc in HEX for dr2, dc2 in HEX for dr3, dc3 in HEX} - {(0, 0)})

def hex_steps3(r, c):
    return [(r + dr, c + dc) for dr, dc in _OFF3]

def neighbourhood_mean(values, coords, allc, rings):
    out = np.full(len(coords), np.nan)
    for k, rc in enumerate(coords):
        nb = []
        for ring in range(1, rings + 1):
            # ring 3 used to be clamped to 2, so --rings 3 silently re-ran the
            # 2-ring neighbourhood. _OFF3 is the real 3-step offset set.
            nb += hex_neighbours(*rc, ring) if ring <= 2 else hex_steps3(*rc)
        # sorted(): set iteration order is not stable, and the resulting
        # summation order changed the mean by ~1e-7, which is enough to
        # defeat exact duplicate-variant detection downstream.
        vals = [values[allc[p]] for p in sorted(set(nb)) if p in allc]
        if vals:
            out[k] = float(np.mean(vals))
    return out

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


def run(a, args):
    from scipy.stats import spearmanr
    sc.pp.filter_cells(a, min_counts=args.min_counts)
    sc.pp.filter_cells(a, min_genes=args.min_genes)
    a.obs["total_counts"] = np.asarray(a.X.sum(1)).ravel()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)

    for nm, genes in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF),
                      ("myel", MYEL), ("kera", KERA)]:
        present = [g for g in genes if g in a.var_names]
        if not present:
            raise SystemExit(f"no genes for {nm}")
        sc.tl.score_genes(a, present, score_name=nm)
    o = a.obs

    if args.state_def == "pham":
        tumour = (o["sel"] > o["sel"].quantile(args.tumour_q)).values
        mitf = np.asarray(a[:, "MITF"].X.todense()).ravel() if "MITF" in a.var_names else None
        if mitf is None:
            raise SystemExit("MITF absent; cannot apply published cutoff")
        hi, lo = mitf > args.mitf_hi, mitf < args.mitf_lo
        keep = tumour & (hi | lo)
        axis_full = np.where(hi, 1.0, np.where(lo, -1.0, np.nan))
        axis = axis_full[keep]
        sel_mask = keep
        n_discarded = int((tumour & ~(hi | lo)).sum())
    else:
        sel_mask = (o["sel"] > o["sel"].quantile(args.tumour_q)).values
        axis = zs(o.loc[sel_mask, "meld"].values) - zs(o.loc[sel_mask, "dedif"].values)
        n_discarded = 0

    if sel_mask.sum() < 100:
        raise SystemExit(f"only {int(sel_mask.sum())} usable tumour spots")

    coords = list(zip(o.loc[sel_mask, "array_row"].astype(int), o.loc[sel_mask, "array_col"].astype(int)))
    allc = {(int(r), int(c)): n for n, (r, c) in enumerate(zip(o["array_row"], o["array_col"]))}
    myel_sel = o.loc[sel_mask, "myel"].values

    I_state = morans_I(axis, coords)
    I_myel = morans_I(myel_sel, coords)
    all_coords = list(allc.keys())
    I_kera = morans_I(o["kera"].values, all_coords)          # positive control
    I_myel_all = morans_I(o["myel"].values, all_coords)

    rng = np.random.default_rng(1)
    ns = np.array([morans_I(rng.permutation(axis), coords) for _ in range(99)])
    nm_ = np.array([morans_I(rng.permutation(myel_sel), coords) for _ in range(99)])

    nb_myel = neighbourhood_mean(o["myel"].values, coords, allc, args.rings)
    ok = ~np.isnan(nb_myel)
    rho, p_naive = spearmanr(axis[ok], nb_myel[ok])

    rows_ = [r for r, _ in coords]; cols_ = [c for _, c in coords]
    R = max(rows_) - min(rows_) + 1; C = max(cols_) - min(cols_) + 1
    # every admissible torus shift, enumerated rather than sampled, so that
    # n_null is a deterministic property of the mask. Threshold matched to
    # pipeline_enum.py (>= 50, not > 50).
    cand = [(dr, dc) for dr in range(R) for dc in range(C)
            if (dr + dc) % 2 == 0 and not (dr == 0 and dc == 0)]
    n_cand_total = len(cand)
    if len(cand) > 4000:
        step = len(cand) / 4000.0
        cand = [cand[int(i * step)] for i in range(4000)]
    null = []
    for _dr, _dc in cand:
        sh = torus_shift(axis, coords, _dr, _dc)
        m = ok & ~np.isnan(sh)
        if m.sum() >= 50:
            null.append(spearmanr(sh[m], nb_myel[m]).statistic)
    null = np.array(null)
    p_shift, _n_valid, _n_dropped, _shift_reason = shift_pvalue(rho, null)

    return dict(
        section_id=args.section_id, cohort=args.cohort, patient_id=args.patient_id,
        tissue_site=args.tissue_site, variant=args.variant, state_def=args.state_def,
        rings=args.rings, tumour_q=args.tumour_q, mitf_hi=args.mitf_hi, mitf_lo=args.mitf_lo,
        substituted_mlg=(args.state_def == "pham"),
        n_spots_qc=a.n_obs, n_state_spots=int(sel_mask.sum()), n_discarded_midrange=n_discarded,
        median_counts=float(np.median(o["total_counts"])),
        morans_I_state=I_state, morans_I_myeloid=I_myel,
        morans_I_myeloid_allspots=I_myel_all, morans_I_keratin_poscontrol=I_kera,
        se_state_perm=float(np.std(ns, ddof=1)), se_myeloid_perm=float(np.std(nm_, ddof=1)),
        p_state_perm=float((np.sum(ns >= I_state) + 1) / (len(ns) + 1)),
        p_myeloid_perm=float((np.sum(nm_ >= I_myel) + 1) / (len(nm_) + 1)),
        rho_state_nbmyeloid=rho, p_naive=p_naive, p_torus_shift=p_shift,
        se_rho_shift=float(np.std(null, ddof=1)) if len(null) > 1 else np.nan, n_null=len(null),
        n_shift_candidates=n_cand_total, n_shift_evaluated=len(cand),
    )

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out", "variant"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--state-def", choices=["pham", "zscore"], default="pham")
    ap.add_argument("--rings", type=int, default=2)
    ap.add_argument("--tumour-q", type=float, default=0.60)
    ap.add_argument("--mitf-hi", type=float, default=1.8)
    ap.add_argument("--mitf-lo", type=float, default=1.5)
    ap.add_argument("--n-perm", type=int, default=199)
    ap.add_argument("--min-counts", type=int, default=500)
    ap.add_argument("--min-genes", type=int, default=200)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        pd.DataFrame([run(a, A)]).to_csv(A.out, index=False)
        print("ok", A.section_id, A.variant)
    except Exception as exc:
        import csv as _csv, traceback
        os.makedirs(os.path.dirname(A.out) or ".", exist_ok=True)
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh); w.writerow(["section_id", "cohort", "variant", "status", "reason"])
            w.writerow([A.section_id, A.cohort, A.variant, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc(); raise SystemExit(1)
