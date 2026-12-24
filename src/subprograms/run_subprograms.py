#!/usr/bin/env python3
"""Prespecified myeloid subprogram analysis (PRESPEC-myeloid-subprograms.md).

Per-section scoring only. All donor-level inference happens downstream.
Frozen pipeline conventions reused verbatim: QC thresholds, tumour selection,
state axis, hex lattice, Moran's I.
"""
import json, sys, os
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats

SEL   = ["PMEL", "MLANA", "TYR", "DCT", "SOX10", "MITF"]
MELD  = ["TYRP1", "SLC45A2", "OCA2", "MLPH", "RAB27A", "GPNMB"]
DEDIF = ["AXL", "NGFR", "SOX9", "WNT5A", "LOXL2", "SERPINE1"]
MYEL  = ["CD68", "CD163", "C1QA", "C1QB", "AIF1", "LYZ", "TYROBP", "FCER1G"]

# Frozen in the prespecification, from the pan-cancer TAM atlas
# (Coulton et al., Nat Commun 2024, 10.1038/s41467-024-49885-8).
PROGRAMS = {
    "SPP1_TREM2":  ["SPP1", "RNASE1", "NUPR1", "TREM2"],
    "IFN_IFNG":    ["CXCL9", "CXCL10", "MMP9", "VAMP5"],
    "IFN_ISG":     ["ISG15", "CXCL10", "CCL8"],
    "Angiogenic":  ["VEGFA", "VCAN", "THBS1", "AREG", "EREG", "IL1B"],
    "Inflammatory":["CCL3L3", "CCL4L2", "CXCL8", "IL1B", "TNF", "CCL4", "CCL3"],
    "HemeClear":   ["SLC40A1", "SELENOP", "CD163", "HMOX1"],
    "Prolif":      ["MKI67", "CDK1"],
}
MIN_GENES_PER_PROGRAM = 2
HEX = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]

def morans_I(vals, coords):
    idx = {rc: n for n, rc in enumerate(coords)}
    dev = vals - np.nanmean(vals)
    num = 0.0; w = 0
    for rc, n in idx.items():
        for dr, dc in HEX:
            j = idx.get((rc[0] + dr, rc[1] + dc))
            if j is not None:
                num += dev[n] * dev[j]; w += 1
    den = np.nansum(dev ** 2)
    return (len(vals) / w) * (num / den) if w and den else np.nan

def nbhd_mean(vals, coords):
    idx = {rc: n for n, rc in enumerate(coords)}
    out = np.full(len(vals), np.nan)
    for rc, n in idx.items():
        js = [idx[(rc[0] + dr, rc[1] + dc)] for dr, dc in HEX
              if (rc[0] + dr, rc[1] + dc) in idx]
        if js: out[n] = np.mean(vals[js])
    return out

def zs(v): return (v - np.mean(v)) / (np.std(v) + 1e-9)

def score(a, genes, name):
    present = [g for g in genes if g in a.var_names]
    if len(present) < MIN_GENES_PER_PROGRAM:
        return None, len(present)
    sc.tl.score_genes(a, present, score_name=name)
    return a.obs[name].values, len(present)

def split_half_reliability(counts, genes_idx, rng):
    """Binomial count-split, score each half, Spearman-Brown corrected."""
    if len(genes_idx) < MIN_GENES_PER_PROGRAM: return np.nan
    sub = counts[:, genes_idx]
    if sp.issparse(sub): sub = np.asarray(sub.todense())
    sub = np.rint(sub).astype(np.int64)
    h1 = rng.binomial(sub, 0.5); h2 = sub - h1
    f = lambda m: np.log1p(m / (m.sum(1, keepdims=True) + 1e-9) * 1e4).mean(1)
    s1, s2 = f(h1), f(h2)
    if np.std(s1) < 1e-12 or np.std(s2) < 1e-12: return np.nan
    r = stats.spearmanr(s1, s2).statistic
    return 2 * r / (1 + r) if r > -1 else np.nan

def main(paths_json, meta_csv, out_csv):
    paths = json.load(open(paths_json))
    meta = pd.read_csv(meta_csv).set_index("section_id")
    by_sec = {}
    for fn, p in paths.items():
        gsm = fn.split("_")[0]
        by_sec.setdefault(gsm, {})
        if fn.endswith(".h5"): by_sec[gsm]["h5"] = p
        elif "tissue_positions" in fn: by_sec[gsm]["pos"] = p
    rows = []
    for gsm in sorted(by_sec):
        f = by_sec[gsm]
        if "h5" not in f or "pos" not in f:
            print(f"{gsm}: missing file, skipped", flush=True); continue
        try:
            a = sc.read_10x_h5(f["h5"]); a.var_names_make_unique()
            X = a.X.tocsr() if not sp.isspmatrix_csr(a.X) else a.X
            ptr, ind = X.indptr, X.indices
            assert (ptr[1:] >= ptr[:-1]).all() and (len(ind) == 0 or
                   (0 <= ind.min() and ind.max() < a.n_vars)), "bad sparse indices"
            pos = pd.read_csv(f["pos"], header=None, index_col=0,
                              names=["barcode", "in_tissue", "array_row", "array_col", "px", "py"])
            common = a.obs_names.intersection(pos.index)
            a = a[common].copy()
            a.obs = a.obs.join(pos.loc[common, ["array_row", "array_col"]])
            sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
            raw = a.X.copy()
            var_names = list(a.var_names)
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
            for nm, g in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF), ("myel", MYEL)]:
                v, _ = score(a, g, nm)
                if v is None: raise ValueError(f"signature {nm} unscoreable")
            o = a.obs
            t = (o["sel"] > o["sel"].quantile(0.60)).values
            if t.sum() < 100: raise ValueError(f"only {t.sum()} tumour spots")
            coords = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))
            state = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)
            rng = np.random.default_rng(abs(hash(gsm)) % (2**32))
            prog_scores = {}
            for pname, genes in PROGRAMS.items():
                v, npres = score(a, genes, "p_" + pname)
                if v is None:
                    rows.append(dict(section_id=gsm, program=pname, n_genes=npres,
                                     status="too_few_genes")); continue
                vt = v[t]
                gi = [var_names.index(g) for g in genes if g in var_names]
                rows.append(dict(
                    section_id=gsm, program=pname, n_genes=npres, status="ok",
                    n_tumour=int(t.sum()),
                    I_program=morans_I(vt, coords),
                    I_state=morans_I(state, coords),
                    I_myeloid=morans_I(o.loc[t, "myel"].values, coords),
                    assoc=stats.spearmanr(state, nbhd_mean(vt, coords),
                                          nan_policy="omit").statistic,
                    reliability=split_half_reliability(raw[t], gi, rng),
                    mean_score=float(np.mean(vt))))
                prog_scores[pname] = vt
            if "IFN_IFNG" in prog_scores and "Angiogenic" in prog_scores:
                k2 = stats.spearmanr(prog_scores["IFN_IFNG"], prog_scores["Angiogenic"]).statistic
                for r in rows:
                    if r["section_id"] == gsm: r["rho_IFNG_Angio"] = k2
            print(f"{gsm}: {t.sum()} tumour spots, {len(prog_scores)} programs", flush=True)
        except Exception as e:
            print(f"{gsm}: FAILED {type(e).__name__}: {e}", flush=True)
            rows.append(dict(section_id=gsm, program=None, status=f"failed:{type(e).__name__}"))
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print("wrote", out_csv)

if __name__ == "__main__":
    main(*sys.argv[1:4])
