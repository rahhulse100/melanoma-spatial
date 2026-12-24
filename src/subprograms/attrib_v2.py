#!/usr/bin/env python3
"""Attribution checks on the corrected ring-2 / all-spot neighbourhood,
for the primary state definition (zscore_r2). Redoes the myeloid control,
leave-one-gene-out and stromal control that were first run on ring-1."""
import json, sys
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, "/home/claude/results/subprog")
from run_subprograms2 import (SEL, MELD, DEDIF, MYEL, PROGRAMS,
                              neighbourhood_mean, zs, score)
STROMA = ["COL1A1","COL1A2","COL3A1","DCN","LUM","POSTN"]
ANG = PROGRAMS["Angiogenic"]; RINGS = 2; TQ = 0.6

def partial(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    Z = np.column_stack([np.ones(len(rz)), rz])
    b = np.linalg.lstsq(Z, np.column_stack([rx, ry]), rcond=None)[0]
    r = np.column_stack([rx, ry]) - Z @ b
    return stats.pearsonr(r[:,0], r[:,1]).statistic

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
        for nm, g in [("sel",SEL),("meld",MELD),("dedif",DEDIF),("myel",MYEL),("stroma",STROMA)]:
            score(a, g, nm)
        score(a, ANG, "ang")
        o = a.obs
        keep = (o["sel"] > o["sel"].quantile(TQ)).values
        if keep.sum() < 100: raise ValueError("too few spots")
        coords = list(zip(o.loc[keep,"array_row"].astype(int), o.loc[keep,"array_col"].astype(int)))
        allc = {(int(r),int(c)): n for n,(r,c) in enumerate(zip(o["array_row"], o["array_col"]))}
        state = zs(o.loc[keep,"meld"].values) - zs(o.loc[keep,"dedif"].values)
        nbm = lambda col: neighbourhood_mean(o[col].values, coords, allc, RINGS)
        nb_ang, nb_mye, nb_str = nbm("ang"), nbm("myel"), nbm("stroma")
        ok = ~(np.isnan(nb_ang)|np.isnan(nb_mye)|np.isnan(nb_str))
        row = dict(section_id=gsm,
            ang_raw=stats.spearmanr(state[ok], nb_ang[ok]).statistic,
            ang_pm=partial(state[ok], nb_ang[ok], nb_mye[ok]),
            ang_ps=partial(state[ok], nb_ang[ok], nb_str[ok]),
            rho_ang_mye=stats.spearmanr(nb_ang[ok], nb_mye[ok]).statistic,
            rho_ang_str=stats.spearmanr(nb_ang[ok], nb_str[ok]).statistic,
            state_vs_mye=stats.spearmanr(state[ok], nb_mye[ok]).statistic,
            state_vs_str=stats.spearmanr(state[ok], nb_str[ok]).statistic)
        present = [g for g in ANG if g in a.var_names]
        for g in present:
            sub = [x for x in present if x != g]
            if len(sub) >= 2:
                score(a, sub, "t"); nb = nbm("t"); o2 = ~np.isnan(nb)
                row[f"drop_{g}"] = stats.spearmanr(state[o2], nb[o2]).statistic
            v = np.asarray(a[:, g].X.todense()).ravel()
            a.obs["t1"] = v; nb1 = nbm("t1"); o1 = ~np.isnan(nb1)
            if np.std(nb1[o1]) > 1e-12:
                row[f"only_{g}"] = stats.spearmanr(state[o1], nb1[o1]).statistic
        # VCAN+THBS1 combined, with stromal control
        vt = [g for g in ["VCAN","THBS1"] if g in a.var_names]
        if len(vt) == 2:
            score(a, vt, "vt"); nb_vt = nbm("vt")
            ok2 = ~(np.isnan(nb_vt)|np.isnan(nb_str))
            row["vt_raw"] = stats.spearmanr(state[ok2], nb_vt[ok2]).statistic
            row["vt_ps"] = partial(state[ok2], nb_vt[ok2], nb_str[ok2])
        rows.append(row); print(f"{gsm}: ok", flush=True)
    except Exception as e:
        print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
pd.DataFrame(rows).to_csv("/home/claude/results/subprog/attrib_v2.csv", index=False)
print("wrote attrib_v2.csv")
