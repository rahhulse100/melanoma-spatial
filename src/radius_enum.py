#!/usr/bin/env python3
"""Neighbourhood association with the radius defined in microns.

Visium spot centres sit 100 um apart; on the array grid array_col steps by 2
between adjacent spots in a row and array_row by 1 between rows, so
x = array_col * 50 um and y = array_row * 100*sqrt(3)/2 um. Defining the
neighbourhood by physical distance lets us match the published radii
(Pham: ~200 um; Chakraborty: 250 um) instead of counting rings.
"""
import argparse, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import SEL, MELD, DEDIF, MYEL, morans_I, torus_shift, zs, load_section

PITCH = 100.0
def to_um(rows, cols):
    return np.c_[np.asarray(cols) * (PITCH / 2.0), np.asarray(rows) * (PITCH * np.sqrt(3) / 2.0)]

def main():
    from scipy.spatial import cKDTree
    from scipy.stats import spearmanr
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--radii-um", default="100,200,250,300,400")
    ap.add_argument("--tumour-q", type=float, default=0.60)
    ap.add_argument("--n-perm", type=int, default=199)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        for nm, g in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
            sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=nm)
        o = a.obs
        t = (o["sel"] > o["sel"].quantile(A.tumour_q)).values
        if t.sum() < 100:
            raise SystemExit(f"only {int(t.sum())} tumour spots")
        axis = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
        coords_hex = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))

        xy_all = to_um(o["array_row"].astype(int), o["array_col"].astype(int))
        xy_sel = to_um(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int))
        tree = cKDTree(xy_all)
        myel_all = o["myel"].values
        rng = np.random.default_rng(3)
        rows_ = [r for r, _ in coords_hex]; cols_ = [c for _, c in coords_hex]
        R = max(rows_) - min(rows_) + 1; C = max(cols_) - min(cols_) + 1

        out = []
        for rad in [float(x) for x in A.radii_um.split(",")]:
            nb = tree.query_ball_point(xy_sel, r=rad + 1e-6)
            self_idx = np.where(t)[0]
            vals = np.full(len(xy_sel), np.nan)
            counts = np.zeros(len(xy_sel), int)
            for k, idxs in enumerate(nb):
                idxs = [j for j in idxs if j != self_idx[k]]
                counts[k] = len(idxs)
                if idxs:
                    vals[k] = float(myel_all[idxs].mean())
            ok = ~np.isnan(vals)
            rho, p_naive = spearmanr(axis[ok], vals[ok])
            null = []
            _cand = [(_a, _b) for _a in range(R) for _b in range(C)
                     if (_a + _b) % 2 == 0 and not (_a == 0 and _b == 0)]
            if len(_cand) > 4000:
                _st = len(_cand) / 4000.0
                _cand = [_cand[int(_k * _st)] for _k in range(4000)]
            for _dr, _dc in _cand:
                sh = torus_shift(axis, coords_hex, _dr, _dc)
                m = ok & ~np.isnan(sh)
                if m.sum() >= 50:
                    null.append(spearmanr(sh[m], vals[m]).statistic)
            null = np.array(null)
            out.append(dict(section_id=A.section_id, cohort=A.cohort, patient_id=A.patient_id,
                            tissue_site=A.tissue_site, radius_um=rad,
                            mean_neighbours=float(counts.mean()), n_tumour_spots=int(t.sum()),
                            morans_I_state=morans_I(axis, coords_hex),
                            morans_I_myeloid=morans_I(o.loc[t, "myel"].values, coords_hex),
                            rho_state_nbmyeloid=rho, p_naive=p_naive,
                            p_torus_shift=float((np.sum(np.abs(null) >= abs(rho)) + 1) / (len(null) + 1)) if len(null) else np.nan,
                            n_null=len(null)))
        pd.DataFrame(out).to_csv(A.out, index=False)
        print("ok", A.section_id, "radii:", [f"{r['radius_um']:.0f}um n={r['mean_neighbours']:.1f}" for r in out])
    except Exception as exc:
        import csv as _csv, traceback
        with open(A.out.replace(".csv", ".failed.csv"), "w", newline="") as fh:
            w = _csv.writer(fh); w.writerow(["section_id","status","reason"])
            w.writerow([A.section_id, "failed", f"{type(exc).__name__}: {exc}"])
        traceback.print_exc(); raise SystemExit(1)

if __name__ == "__main__":
    main()
