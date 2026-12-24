#!/usr/bin/env python3
"""Is the angiogenic association myeloid, or just tumour hypoxia?

Partial correlation of state against neighbourhood angiogenic score,
controlling for neighbourhood total myeloid score. Sensitivity analysis,
beyond the prespecification, labelled as such.
"""
import json, sys
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, "/home/claude/results/subprog")
from run_subprograms import (SEL, MELD, DEDIF, MYEL, PROGRAMS, morans_I,
                             nbhd_mean, zs, score)

def partial_spearman(x, y, z):
    """Spearman partial correlation of x and y given z, via rank residuals."""
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    Z = np.column_stack([np.ones(len(rz)), rz])
    b = np.linalg.lstsq(Z, np.column_stack([rx, ry]), rcond=None)[0]
    res = np.column_stack([rx, ry]) - Z @ b
    return stats.pearsonr(res[:, 0], res[:, 1]).statistic

paths = json.load(open("/home/claude/results/validation/visium_paths.json"))
by = {}
for fn, p in paths.items():
    g = fn.split("_")[0]; by.setdefault(g, {})
    by[g]["h5" if fn.endswith(".h5") else "pos"] = p

rows = []
for gsm in sorted(by):
    f = by[gsm]
    try:
        a = sc.read_10x_h5(f["h5"]); a.var_names_make_unique()
        pos = pd.read_csv(f["pos"], header=None, index_col=0,
                          names=["barcode","in_tissue","array_row","array_col","px","py"])
        common = a.obs_names.intersection(pos.index); a = a[common].copy()
        a.obs = a.obs.join(pos.loc[common, ["array_row","array_col"]])
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        for nm, g in [("sel",SEL),("meld",MELD),("dedif",DEDIF),("myel",MYEL)]:
            score(a, g, nm)
        score(a, PROGRAMS["Angiogenic"], "ang")
        o = a.obs; t = (o["sel"] > o["sel"].quantile(0.60)).values
        if t.sum() < 100: raise ValueError("too few tumour spots")
        coords = list(zip(o.loc[t,"array_row"].astype(int), o.loc[t,"array_col"].astype(int)))
        state = zs(o.loc[t,"meld"].values) - zs(o.loc[t,"dedif"].values)
        nb_ang = nbhd_mean(o.loc[t,"ang"].values, coords)
        nb_mye = nbhd_mean(o.loc[t,"myel"].values, coords)
        ok = ~(np.isnan(nb_ang) | np.isnan(nb_mye))
        rows.append(dict(section_id=gsm,
            raw=stats.spearmanr(state[ok], nb_ang[ok]).statistic,
            partial=partial_spearman(state[ok], nb_ang[ok], nb_mye[ok]),
            rho_ang_mye=stats.spearmanr(nb_ang[ok], nb_mye[ok]).statistic,
            state_vs_myeloid=stats.spearmanr(state[ok], nb_mye[ok]).statistic))
        print(f"{gsm}: raw {rows[-1]['raw']:+.3f} partial {rows[-1]['partial']:+.3f} "
              f"(ang~mye {rows[-1]['rho_ang_mye']:+.2f})", flush=True)
    except Exception as e:
        print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
pd.DataFrame(rows).to_csv("/home/claude/results/subprog/confound_check.csv", index=False)
print("wrote confound_check.csv")
