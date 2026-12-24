#!/usr/bin/env python3
"""Do VCAN and THBS1 track melanoma state beyond the stromal compartment?

Partial correlation of state against neighbourhood VCAN/THBS1, controlling for
the paper's own stromal signature. Sensitivity analysis, beyond the prespec.
"""
import json, sys
import numpy as np, pandas as pd, scanpy as sc
from scipy import stats
sys.path.insert(0, "/home/claude/results/subprog")
from run_subprograms import SEL, MELD, DEDIF, MYEL, nbhd_mean, zs, score

STROMA = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "POSTN"]
TARGETS = {"VCAN_THBS1": ["VCAN", "THBS1"], "VCAN": ["VCAN"], "THBS1": ["THBS1"]}

def partial(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    Z = np.column_stack([np.ones(len(rz)), rz])
    b = np.linalg.lstsq(Z, np.column_stack([rx, ry]), rcond=None)[0]
    r = np.column_stack([rx, ry]) - Z @ b
    return stats.pearsonr(r[:, 0], r[:, 1]).statistic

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
        o = a.obs; t = (o["sel"] > o["sel"].quantile(0.60)).values
        if t.sum() < 100: raise ValueError("too few tumour spots")
        coords = list(zip(o.loc[t,"array_row"].astype(int), o.loc[t,"array_col"].astype(int)))
        state = zs(o.loc[t,"meld"].values) - zs(o.loc[t,"dedif"].values)
        nb_str = nbhd_mean(o.loc[t,"stroma"].values, coords)
        row = dict(section_id=gsm,
                   state_vs_stroma=np.nan, )
        for tag, genes in TARGETS.items():
            present = [g for g in genes if g in a.var_names]
            if not present: continue
            score(a, present, "tg") if len(present) > 1 else None
            v = (a.obs["tg"].values if len(present) > 1
                 else np.asarray(a[:, present[0]].X.todense()).ravel())
            nb = nbhd_mean(v[t], coords)
            ok = ~(np.isnan(nb) | np.isnan(nb_str))
            row[f"raw_{tag}"] = stats.spearmanr(state[ok], nb[ok]).statistic
            row[f"partial_{tag}"] = partial(state[ok], nb[ok], nb_str[ok])
            row[f"rho_{tag}_stroma"] = stats.spearmanr(nb[ok], nb_str[ok]).statistic
        ok = ~np.isnan(nb_str)
        row["state_vs_stroma"] = stats.spearmanr(state[ok], nb_str[ok]).statistic
        rows.append(row)
        print(f"{gsm}: VCAN_THBS1 raw {row.get('raw_VCAN_THBS1', float('nan')):+.3f} "
              f"partial {row.get('partial_VCAN_THBS1', float('nan')):+.3f} "
              f"(target~stroma {row.get('rho_VCAN_THBS1_stroma', float('nan')):+.2f})", flush=True)
    except Exception as e:
        print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
pd.DataFrame(rows).to_csv("/home/claude/results/subprog/stroma_control.csv", index=False)
print("wrote stroma_control.csv")
