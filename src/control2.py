#!/usr/bin/env python3
"""Second positive control, for sections with no epidermis.

The keratinocyte control only fires where epidermis exists, so it validates the
pipeline on the two primary cutaneous sections and is silent on the other 27.
Collagen/ECM-rich stroma forms spatially coherent bands in essentially any solid
tumour section, so it provides a positive control that applies to metastases.
"""
import argparse, os, sys
import numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import SEL, MYEL, morans_I, zs, load_section

STROMA = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "POSTN"]
KERA   = ["KRT1", "KRT10", "KRT14", "KRT5", "DSP", "KRT2"]
assert not (set(STROMA) & (set(SEL) | set(MYEL) | set(KERA))), "control sets must be disjoint"

def main():
    ap = argparse.ArgumentParser()
    for k in ("section-id", "cohort", "h5", "positions", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--patient-id", default=""); ap.add_argument("--tissue-site", default="")
    ap.add_argument("--tumour-q", type=float, default=0.60)
    A = ap.parse_args()
    try:
        a = load_section(A.h5, A.positions)
        sc.pp.filter_cells(a, min_counts=500); sc.pp.filter_cells(a, min_genes=200)
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        found = {}
        for nm, gset in [("sel", SEL), ("stroma", STROMA), ("kera", KERA), ("myel", MYEL)]:
            present = [x for x in gset if x in a.var_names]
            found[nm] = len(present)
            sc.tl.score_genes(a, present, score_name=nm)
        o = a.obs
        allc = list(zip(o["array_row"].astype(int), o["array_col"].astype(int)))
        t = (o["sel"] > o["sel"].quantile(A.tumour_q)).values
        tc = list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))
        row = dict(section_id=A.section_id, cohort=A.cohort, patient_id=A.patient_id,
                   tissue_site=A.tissue_site, n_spots=int(len(o)), n_tumour=int(t.sum()),
                   n_stroma_genes=found["stroma"], n_kera_genes=found["kera"],
                   I_stroma_all=morans_I(zs(o["stroma"].values), allc),
                   I_kera_all=morans_I(zs(o["kera"].values), allc),
                   I_myel_all=morans_I(zs(o["myel"].values), allc),
                   I_stroma_tumour=morans_I(zs(o.loc[t, "stroma"].values), tc))
        pd.DataFrame([row]).to_csv(A.out, index=False)
    except Exception as e:
        pd.DataFrame([dict(section_id=A.section_id, status="failed",
                           reason=f"{type(e).__name__}: {e}")]
                     ).to_csv(A.out.replace(".csv", ".failed.csv"), index=False)

if __name__ == "__main__":
    main()
