#!/usr/bin/env python3
"""Which gene carries the angiogenic association, and is it myeloid at all?

Leave-one-gene-out and single-gene associations for the angiogenic program.
Sensitivity analysis, beyond the prespecification.
"""
import json, sys
import numpy as np, pandas as pd, scanpy as sc
from scipy import stats
sys.path.insert(0, "/home/claude/results/subprog")
from run_subprograms import SEL, MELD, DEDIF, MYEL, PROGRAMS, nbhd_mean, zs, score

ANG = PROGRAMS["Angiogenic"]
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
        for nm, g in [("sel",SEL),("meld",MELD),("dedif",DEDIF)]:
            score(a, g, nm)
        o = a.obs; t = (o["sel"] > o["sel"].quantile(0.60)).values
        if t.sum() < 100: raise ValueError("too few tumour spots")
        coords = list(zip(o.loc[t,"array_row"].astype(int), o.loc[t,"array_col"].astype(int)))
        state = zs(o.loc[t,"meld"].values) - zs(o.loc[t,"dedif"].values)
        present = [g for g in ANG if g in a.var_names]
        def assoc_of(genes, tag):
            if len(genes) < 1: return
            if len(genes) == 1:
                v = np.asarray(a[:, genes[0]].X.todense()).ravel()
            else:
                score(a, genes, "tmp"); v = a.obs["tmp"].values
            nb = nbhd_mean(v[t], coords); ok = ~np.isnan(nb)
            if np.std(nb[ok]) < 1e-12: return
            rows.append(dict(section_id=gsm, variant=tag,
                             assoc=stats.spearmanr(state[ok], nb[ok]).statistic))
        assoc_of(present, "full")
        for g in present:
            assoc_of([x for x in present if x != g], f"drop_{g}")
            assoc_of([g], f"only_{g}")
        print(f"{gsm}: {len(present)} angiogenic genes present", flush=True)
    except Exception as e:
        print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
pd.DataFrame(rows).to_csv("/home/claude/results/subprog/angio_dissect.csv", index=False)
print("wrote angio_dissect.csv")
