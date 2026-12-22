#!/usr/bin/env python3
"""Does the organisation asymmetry survive removing sequencing-depth structure?

Moran's I of log total counts per spot is the most spatially autocorrelated
feature in these sections, so any expression score can inherit structure from
capture efficiency. Here both signature scores are residualised on log counts
and detected-gene count per spot, and Moran's I is recomputed on the residuals.
"""
import argparse, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import SEL, MELD, DEDIF, MYEL, morans_I, zs, load_section

def residualise(y, covars):
    X = np.c_[np.ones(len(y)), np.c_[covars].T]
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta

def main():
    from scipy.stats import spearmanr
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--tumour-q", type=float, default=0.60)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        counts = np.asarray(a.X.sum(1)).ravel()
        ngenes = np.asarray((a.X > 0).sum(1)).ravel()
        a.obs["log_counts"] = np.log1p(counts); a.obs["n_genes"] = ngenes
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        for nm, g in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
            sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=nm)
        o = a.obs
        t = (o["sel"] > o["sel"].quantile(A.tumour_q)).values
        if t.sum() < 100:
            raise SystemExit(f"only {int(t.sum())} tumour spots")
        coords = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))
        lc = o.loc[t, "log_counts"].values; ng = np.log1p(o.loc[t, "n_genes"].values)

        axis = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
        myel = o.loc[t, "myel"].values
        axis_r = residualise(axis, [lc, ng])
        myel_r = residualise(myel, [lc, ng])

        pd.DataFrame([dict(
            section_id=A.section_id, cohort=A.cohort, patient_id=A.patient_id,
            tissue_site=A.tissue_site, n_tumour_spots=int(t.sum()),
            I_state=morans_I(axis, coords), I_myeloid=morans_I(myel, coords),
            I_state_depthres=morans_I(axis_r, coords), I_myeloid_depthres=morans_I(myel_r, coords),
            I_logcounts=morans_I(lc, coords),
            r_state_depth=spearmanr(axis, lc).statistic,
            r_myeloid_depth=spearmanr(myel, lc).statistic,
            var_explained_state=1 - np.var(axis_r) / (np.var(axis) + 1e-12),
            var_explained_myeloid=1 - np.var(myel_r) / (np.var(myel) + 1e-12))]).to_csv(A.out, index=False)
        print("ok", A.section_id)
    except Exception as exc:
        import csv as _csv, traceback
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh); w.writerow(["section_id","status","reason"])
            w.writerow([A.section_id, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc(); raise SystemExit(1)

if __name__ == "__main__":
    main()
