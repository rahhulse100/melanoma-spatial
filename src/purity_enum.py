#!/usr/bin/env python3
"""Does the state-myeloid relationship survive adjustment for spot composition?

A Visium spot mixes cell types. Apparent myeloid signal rises as tumour
content falls, so any state-to-myeloid relationship may be a mixing artefact.
Two tests:
 1. partial Spearman of (state axis, neighbourhood myeloid) controlling for
    the centre spot's lineage score and its neighbourhood's mean lineage score;
 2. Moran's I of the lineage score itself, to see whether the myeloid
    compartment's spatial organisation merely tracks tissue composition.
"""
import argparse, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import SEL, MELD, DEDIF, MYEL, morans_I, torus_shift, zs, load_section
from radius import to_um

def partial_spearman(x, y, covars):
    """Spearman of x,y after regressing both on covars (rank-transformed)."""
    from scipy.stats import rankdata, spearmanr
    X = np.c_[[rankdata(c) for c in covars]].T
    X = np.c_[np.ones(len(x)), X]
    rx = rankdata(x); ry = rankdata(y)
    bx, *_ = np.linalg.lstsq(X, rx, rcond=None)
    by, *_ = np.linalg.lstsq(X, ry, rcond=None)
    return spearmanr(rx - X @ bx, ry - X @ by)

def main():
    from scipy.spatial import cKDTree
    from scipy.stats import spearmanr
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--radius-um", type=float, default=200.0)
    ap.add_argument("--tumour-q", type=float, default=0.60)
    ap.add_argument("--n-perm", type=int, default=199)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        a.obs["log_counts"] = np.log1p(np.asarray(a.X.sum(1)).ravel())
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        for nm, g in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
            sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=nm)
        o = a.obs
        t = (o["sel"] > o["sel"].quantile(A.tumour_q)).values
        if t.sum() < 100:
            raise SystemExit(f"only {int(t.sum())} tumour spots")
        axis = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
        coords = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))

        xy_all = to_um(o["array_row"].astype(int), o["array_col"].astype(int))
        xy_sel = xy_all[t]
        tree = cKDTree(xy_all); self_idx = np.where(t)[0]
        myel_all = o["myel"].values; sel_all = o["sel"].values
        nb_myel = np.full(t.sum(), np.nan); nb_sel = np.full(t.sum(), np.nan)
        for k, idxs in enumerate(tree.query_ball_point(xy_sel, r=A.radius_um + 1e-6)):
            idxs = [j for j in idxs if j != self_idx[k]]
            if idxs:
                nb_myel[k] = myel_all[idxs].mean(); nb_sel[k] = sel_all[idxs].mean()
        ok = ~np.isnan(nb_myel) & ~np.isnan(nb_sel)

        rho_raw, p_raw = spearmanr(axis[ok], nb_myel[ok])
        covars = [o.loc[t, "sel"].values[ok], nb_sel[ok], o.loc[t, "log_counts"].values[ok]]
        rho_adj, p_adj = partial_spearman(axis[ok], nb_myel[ok], covars)

        rng = np.random.default_rng(11)
        rows_ = [r for r, _ in coords]; cols_ = [c for _, c in coords]
        R = max(rows_) - min(rows_) + 1; C = max(cols_) - min(cols_) + 1
        null = []
        _cand = [(_a, _b) for _a in range(R) for _b in range(C)
                 if (_a + _b) % 2 == 0 and not (_a == 0 and _b == 0)]
        if len(_cand) > 4000:
            _st = len(_cand) / 4000.0
            _cand = [_cand[int(_k * _st)] for _k in range(4000)]
        for _dr, _dc in _cand:
            sh = torus_shift(axis, coords, _dr, _dc)
            m = ok & ~np.isnan(sh)
            if m.sum() >= 50:
                null.append(partial_spearman(sh[m], nb_myel[m],
                            [o.loc[t,'sel'].values[m], nb_sel[m], o.loc[t,'log_counts'].values[m]]).statistic)
        null = np.array(null)

        pd.DataFrame([dict(
            section_id=A.section_id, cohort=A.cohort, patient_id=A.patient_id,
            tissue_site=A.tissue_site, n_tumour_spots=int(t.sum()), radius_um=A.radius_um,
            morans_I_state=morans_I(axis, coords),
            morans_I_myeloid=morans_I(o.loc[t, "myel"].values, coords),
            morans_I_lineage_purityproxy=morans_I(o.loc[t, "sel"].values, coords),
            morans_I_logcounts=morans_I(o.loc[t, "log_counts"].values, coords),
            rho_raw=rho_raw, p_raw=p_raw, rho_purity_adjusted=rho_adj, p_adj_naive=p_adj,
            p_adj_torus=float((np.sum(np.abs(null) >= abs(rho_adj)) + 1) / (len(null) + 1)) if len(null) else np.nan,
            corr_state_vs_purity=spearmanr(axis[ok], o.loc[t,'sel'].values[ok]).statistic,
            corr_nbmyel_vs_nbpurity=spearmanr(nb_myel[ok], nb_sel[ok]).statistic,
            n_null=len(null))]).to_csv(A.out, index=False)
        print(f"ok {A.section_id} rho_raw={rho_raw:.3f} rho_adj={rho_adj:.3f}")
    except Exception as exc:
        import csv as _csv, traceback
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh); w.writerow(["section_id","status","reason"])
            w.writerow([A.section_id, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc(); raise SystemExit(1)

if __name__ == "__main__":
    main()
