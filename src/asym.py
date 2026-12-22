#!/usr/bin/env python3
"""Asymmetry in spatial organisation, against expression-matched nulls.

The comparison of Moran's I between the state axis and the myeloid score is
confounded by how well each signature is measured: a signature on abundant,
cell-type-restricted genes will show more autocorrelation than one on weaker
genes even with identical underlying structure. For each real signature we
therefore draw random gene sets matched on gene count and mean-expression
decile, score them identically, and express the observed Moran's I as a
standardised departure from that signature's own matched null.
"""
import argparse, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import SEL, MELD, DEDIF, MYEL, morans_I, zs, load_section

def matched_sets(adata, genes, n_sets, rng):
    """Random gene sets matched to `genes` on count and mean-expression decile."""
    mean = np.asarray(adata.X.mean(0)).ravel()
    order = np.argsort(mean)
    decile = np.empty(len(mean), int)
    decile[order] = (np.arange(len(mean)) * 10 // len(mean))
    idx = {g: i for i, g in enumerate(adata.var_names)}
    target = [idx[g] for g in genes if g in idx]
    want = {}
    for i in target:
        want[decile[i]] = want.get(decile[i], 0) + 1
    pools = {d: np.where(decile == d)[0] for d in want}
    out = []
    for _ in range(n_sets):
        pick = []
        for d, k in want.items():
            pool = np.setdiff1d(pools[d], target, assume_unique=False)
            if len(pool) >= k:
                pick += list(rng.choice(pool, k, replace=False))
        out.append([adata.var_names[i] for i in pick])
    return out, len(target)

def main():
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--n-matched", type=int, default=50)
    ap.add_argument("--tumour-q", type=float, default=0.60)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        rng = np.random.default_rng(7)

        for nm, g in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
            sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=nm)
        o = a.obs
        t = (o["sel"] > o["sel"].quantile(A.tumour_q)).values
        coords = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))
        if t.sum() < 100:
            raise SystemExit(f"only {int(t.sum())} tumour spots")

        axis_obs = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
        I_state = morans_I(axis_obs, coords)
        I_myel = morans_I(o.loc[t, "myel"].values, coords)

        # matched nulls, scored and measured exactly as the real signatures are
        res = {}
        for nm, genes in [("state", MELD + DEDIF), ("myeloid", MYEL)]:
            sets_, n_used = matched_sets(a, genes, A.n_matched, rng)
            vals = []
            for j, gs in enumerate(sets_):
                if not gs:
                    continue
                key = f"_null{nm}{j}"
                sc.tl.score_genes(a, gs, score_name=key)
                vals.append(morans_I(a.obs.loc[t, key].values, coords))
                del a.obs[key]
            vals = np.array(vals)
            res[nm] = dict(null_mean=float(vals.mean()), null_sd=float(vals.std(ddof=1)),
                           n_null=len(vals), n_genes_used=n_used)

        z_state = (I_state - res["state"]["null_mean"]) / (res["state"]["null_sd"] + 1e-12)
        z_myel = (I_myel - res["myeloid"]["null_mean"]) / (res["myeloid"]["null_sd"] + 1e-12)

        row = dict(section_id=A.section_id, cohort=A.cohort, patient_id=A.patient_id,
                   tissue_site=A.tissue_site, n_tumour_spots=int(t.sum()),
                   morans_I_state=I_state, morans_I_myeloid=I_myel,
                   null_mean_state=res["state"]["null_mean"], null_sd_state=res["state"]["null_sd"],
                   null_mean_myeloid=res["myeloid"]["null_mean"], null_sd_myeloid=res["myeloid"]["null_sd"],
                   z_state=z_state, z_myeloid=z_myel, z_difference=z_myel - z_state,
                   n_matched_state=res["state"]["n_null"], n_matched_myeloid=res["myeloid"]["n_null"])
        pd.DataFrame([row]).to_csv(A.out, index=False)
        print("ok", A.section_id, f"z_state={z_state:.2f} z_myeloid={z_myel:.2f}")
    except Exception as exc:
        import csv as _csv, traceback
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh); w.writerow(["section_id","status","reason"])
            w.writerow([A.section_id, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc(); raise SystemExit(1)

if __name__ == "__main__":
    main()
