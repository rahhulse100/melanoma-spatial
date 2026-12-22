"""Compartment-resolved spatial correlogram.

Moran's I across increasing lag (ring 1..K) for every scored compartment, per
section. A single first-ring Moran's I conflates three situations: structure
finer than the spot pitch, low signal-to-noise, and structure coarser than the
section. The decay curve separates them, and makes the effective sample size
interpretable, since n_eff is itself a functional of the correlogram.

Requires a correct ring function. pipeline.hex_neighbours branches only on
ring == 1 and returns rings 1 and 2 unioned for every larger value, so ring 3+
was unreachable; rings here are built by breadth-first search on the hex
adjacency graph, giving spots at exactly graph distance k.
"""
import argparse, sys
import numpy as np, pandas as pd, scanpy as sc
from pipeline import SEL, MELD, DEDIF, MYEL, zs, load_section, HEX

KERA   = ["KRT1", "KRT10", "KRT14", "KRT5", "DSP", "KRT2"]
STROMA = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "POSTN"]


def hex_ring(k):
    """Offsets at exactly graph distance k on the Visium hex lattice (BFS)."""
    seen = {(0, 0)}
    frontier = {(0, 0)}
    for _ in range(k):
        nxt = set()
        for (r, c) in frontier:
            for dr, dc in HEX:
                p = (r + dr, c + dc)
                if p not in seen:
                    nxt.add(p)
        seen |= nxt
        frontier = nxt
    return sorted(frontier)


def morans_I_lag(vals, coords, offsets):
    """Moran's I at one lag, binary row-unstandardised weights, NaN-safe."""
    idx = {rc: n for n, rc in enumerate(coords)}
    v = np.asarray(vals, float)
    good = ~np.isnan(v)
    mu = np.nanmean(v)
    dev = v - mu
    num = 0.0
    w = 0
    for n, (r, c) in enumerate(coords):
        if not good[n]:
            continue
        for dr, dc in offsets:
            j = idx.get((r + dr, c + dc))
            if j is not None and good[j]:
                num += dev[n] * dev[j]
                w += 1
    den = float(np.nansum(dev[good] ** 2))
    if w == 0 or den == 0:
        return np.nan, w
    return (good.sum() / w) * (num / den), w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section-id", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--patient-id", default="")
    ap.add_argument("--h5", required=True)
    ap.add_argument("--positions", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-ring", type=int, default=8)
    ap.add_argument("--tumour-q", type=float, default=0.6)
    a = ap.parse_args()

    ad = load_section(a.h5, a.positions)
    sc.pp.filter_cells(ad, min_counts=500)
    sc.pp.filter_cells(ad, min_genes=200)
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)

    found = {}
    for nm, genes in [("sel", SEL), ("meld", MELD), ("dedif", DEDIF),
                      ("myel", MYEL), ("kera", KERA), ("stroma", STROMA)]:
        present = [g for g in genes if g in ad.var_names]
        found[nm] = len(present)
        if not present:
            raise SystemExit(f"{a.section_id}: no genes found for signature {nm}")
        sc.tl.score_genes(ad, present, score_name=nm)

    o = ad.obs
    t = (o["sel"] > o["sel"].quantile(a.tumour_q)).values
    if t.sum() < 100:
        raise SystemExit(f"{a.section_id}: only {t.sum()} tumour spots, too few")

    coords_all = list(zip(o["array_row"].astype(int), o["array_col"].astype(int)))
    coords_t = [rc for rc, keep in zip(coords_all, t) if keep]
    axis = zs(o.loc[t, "meld"].values) - zs(o.loc[t, "dedif"].values)

    fields = {
        "state":           (axis,                        coords_t),
        "meld_only":       (zs(o.loc[t, "meld"].values),  coords_t),
        "dedif_only":      (zs(o.loc[t, "dedif"].values), coords_t),
        "myeloid_tumour":  (o.loc[t, "myel"].values,      coords_t),
        "myeloid_all":     (o["myel"].values,             coords_all),
        "stroma_all":      (o["stroma"].values,           coords_all),
        "kera_all":        (o["kera"].values,             coords_all),
        "lineage_tumour":  (o.loc[t, "sel"].values,       coords_t),
    }

    rows = []
    for k in range(1, a.max_ring + 1):
        offs = hex_ring(k)
        for nm, (v, cs) in fields.items():
            I, w = morans_I_lag(v, cs, offs)
            rows.append(dict(section_id=a.section_id, cohort=a.cohort,
                             patient_id=a.patient_id, ring=k, n_offsets=len(offs),
                             field=nm, morans_I=I, n_pairs=w, n_spots=len(cs)))
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(f"{a.section_id}: wrote {len(rows)} rows, rings 1-{a.max_ring}")


if __name__ == "__main__":
    main()
