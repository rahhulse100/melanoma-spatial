#!/usr/bin/env python3
"""Myeloid subprogram scoring, matching pipeline2.py exactly.

Corrects two deviations in the first version: the neighbourhood mean now uses
two rings (18 positions) and is taken over ALL spots, as the published
analysis does, not one ring over tumour spots only. Runs all three state
definitions, completing the 21-test secondary family.
"""
import json, sys, zlib
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats

SEL   = ["PMEL","MLANA","TYR","DCT","SOX10","MITF"]
MELD  = ["TYRP1","SLC45A2","OCA2","MLPH","RAB27A","GPNMB"]
DEDIF = ["AXL","NGFR","SOX9","WNT5A","LOXL2","SERPINE1"]
MYEL  = ["CD68","CD163","C1QA","C1QB","AIF1","LYZ","TYROBP","FCER1G"]
PROGRAMS = {
    "SPP1_TREM2":  ["SPP1","RNASE1","NUPR1","TREM2"],
    "IFN_IFNG":    ["CXCL9","CXCL10","MMP9","VAMP5"],
    "IFN_ISG":     ["ISG15","CXCL10","CCL8"],
    "Angiogenic":  ["VEGFA","VCAN","THBS1","AREG","EREG","IL1B"],
    "Inflammatory":["CCL3L3","CCL4L2","CXCL8","IL1B","TNF","CCL4","CCL3"],
    "HemeClear":   ["SLC40A1","SELENOP","CD163","HMOX1"],
    "Prolif":      ["MKI67","CDK1"],
}
# variant: (state_def, rings, tumour_q)  -- from enum_grid_table.csv
VARIANTS = {"pham_r2": ("pham", 2, 0.6),
            "zscore_r2": ("zscore", 2, 0.6),
            "zscore_q50": ("zscore", 2, 0.5)}
MITF_HI, MITF_LO = 1.8, 1.5
MIN_GENES = 2
HEX = [(-1,-1),(-1,1),(0,-2),(0,2),(1,-1),(1,1)]

def hex_neighbours(r, c, ring=1):
    if ring == 1: return [(r+dr, c+dc) for dr, dc in HEX]
    out = set()
    for dr, dc in HEX:
        for dr2, dc2 in HEX:
            p = (r+dr+dr2, c+dc+dc2)
            if p != (r, c): out.add(p)
    return sorted(out)

def neighbourhood_mean(values, coords, allc, rings):
    out = np.full(len(coords), np.nan)
    for k, rc in enumerate(coords):
        nb = []
        for ring in range(1, rings+1):
            nb += hex_neighbours(*rc, ring if ring <= 2 else 2)
        vals = [values[allc[p]] for p in set(nb) if p in allc]
        if vals: out[k] = float(np.mean(vals))
    return out

def morans_I(vals, coords):
    idx = {rc: n for n, rc in enumerate(coords)}
    dev = vals - np.nanmean(vals); num = 0.0; w = 0
    for rc, n in idx.items():
        for dr, dc in HEX:
            j = idx.get((rc[0]+dr, rc[1]+dc))
            if j is not None: num += dev[n]*dev[j]; w += 1
    den = np.nansum(dev**2)
    return (len(vals)/w)*(num/den) if w and den else np.nan

def zs(v): return (v - np.mean(v)) / (np.std(v) + 1e-9)

def score(a, genes, name):
    present = [g for g in genes if g in a.var_names]
    if len(present) < MIN_GENES: return None, len(present)
    sc.tl.score_genes(a, present, score_name=name)
    return a.obs[name].values, len(present)

def reliability(counts, gidx, rng):
    if len(gidx) < MIN_GENES: return np.nan
    sub = counts[:, gidx]
    if sp.issparse(sub): sub = np.asarray(sub.todense())
    sub = np.rint(sub).astype(np.int64)
    h1 = rng.binomial(sub, 0.5); h2 = sub - h1
    f = lambda m: np.log1p(m/(m.sum(1, keepdims=True)+1e-9)*1e4).mean(1)
    s1, s2 = f(h1), f(h2)
    if np.std(s1) < 1e-12 or np.std(s2) < 1e-12: return np.nan
    r = stats.spearmanr(s1, s2).statistic
    return 2*r/(1+r) if r > -1 else np.nan

def main():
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
            X = a.X.tocsr() if not sp.isspmatrix_csr(a.X) else a.X
            assert (X.indptr[1:] >= X.indptr[:-1]).all()
            pos = pd.read_csv(f["pos"], header=None, index_col=0,
                              names=["barcode","in_tissue","array_row","array_col","px","py"])
            common = a.obs_names.intersection(pos.index); a = a[common].copy()
            a.obs = a.obs.join(pos.loc[common, ["array_row","array_col"]])
            sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
            raw = a.X.copy(); vnames = list(a.var_names)
            mitf_raw = (np.asarray(a[:, "MITF"].X.todense()).ravel()
                        if "MITF" in a.var_names else None)
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
            mitf = np.asarray(a[:, "MITF"].X.todense()).ravel() if "MITF" in a.var_names else None
            for nm, g in [("sel",SEL),("meld",MELD),("dedif",DEDIF),("myel",MYEL)]:
                if score(a, g, nm)[0] is None: raise ValueError(f"{nm} unscoreable")
            for pn, pg in PROGRAMS.items(): score(a, pg, "p_"+pn)
            o = a.obs
            allc = {(int(r), int(c)): n for n, (r, c) in enumerate(zip(o["array_row"], o["array_col"]))}
            # Deterministic per-section seed. hash() is randomised per process
            # under PYTHONHASHSEED, which made reliability irreproducible.
            rng = np.random.default_rng(abs(zlib.crc32(gsm.encode())) % (2**32))
            for vname, (sdef, rings, tq) in VARIANTS.items():
                if sdef == "pham":
                    if mitf is None: 
                        print(f"{gsm}/{vname}: MITF absent, skipped", flush=True); continue
                    tumour = (o["sel"] > o["sel"].quantile(tq)).values
                    hi, lo = mitf > MITF_HI, mitf < MITF_LO
                    keep = tumour & (hi | lo)
                    axis = np.where(hi, 1.0, np.where(lo, -1.0, np.nan))[keep]
                else:
                    keep = (o["sel"] > o["sel"].quantile(tq)).values
                    axis = zs(o.loc[keep,"meld"].values) - zs(o.loc[keep,"dedif"].values)
                if keep.sum() < 100:
                    print(f"{gsm}/{vname}: {keep.sum()} spots, skipped", flush=True); continue
                coords = list(zip(o.loc[keep,"array_row"].astype(int), o.loc[keep,"array_col"].astype(int)))
                for pn, pg in PROGRAMS.items():
                    col = "p_"+pn
                    if col not in o: continue
                    nb = neighbourhood_mean(o[col].values, coords, allc, rings)
                    ok = ~(np.isnan(nb) | np.isnan(axis))
                    if ok.sum() < 50: continue
                    gi = [vnames.index(g) for g in pg if g in vnames]
                    rows.append(dict(section_id=gsm, variant=vname, program=pn,
                        n_spots=int(keep.sum()), n_genes=len(gi),
                        assoc=stats.spearmanr(axis[ok], nb[ok]).statistic,
                        I_program=morans_I(o.loc[keep, col].values, coords),
                        reliability=reliability(raw[keep], gi, rng)))
            print(f"{gsm}: done", flush=True)
        except Exception as e:
            print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
    pd.DataFrame(rows).to_csv("/home/claude/results/subprog/subprogram_v2.csv", index=False)
    print("wrote subprogram_v2.csv")

if __name__ == "__main__":
    main()
