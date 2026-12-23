"""Calibration and power of the torus-shift null on REAL section masks.

Unlike the complete-torus simulation, here the lattice is the actual irregular
set of tumour spots, so marginals are not preserved by construction and the
realised size of the test is an empirical question.
"""
import argparse, sys, os
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.stats import rankdata
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P
import scanpy as sc

ALPHAS = (0.0, 0.1, 0.2, 0.3, 0.5)
NREP, NSHIFT, MIN_OVERLAP = 40, 99, 50


def tumour_coords(h5, positions, min_counts, min_genes, tumour_q):
    a = P.load_section(h5, positions)
    sc.pp.filter_cells(a, min_counts=min_counts)
    sc.pp.filter_cells(a, min_genes=min_genes)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    present = [g for g in P.SEL if g in a.var_names]
    sc.tl.score_genes(a, present, score_name="sel")
    o = a.obs
    t = (o["sel"] > o["sel"].quantile(tumour_q)).values
    return list(zip(o.loc[t, "array_row"].astype(int), o.loc[t, "array_col"].astype(int)))


def build_shift_maps(coords, rng):
    idx = {rc: n for n, rc in enumerate(coords)}
    rows = [r for r, _ in coords]; cols = [c for _, c in coords]
    R = max(rows) - min(rows) + 1; C = max(cols) - min(cols) + 1
    r0, c0 = min(rows), min(cols)
    cand = [(a, b) for a in range(R) for b in range(C)
            if (a + b) % 2 == 0 and not (a == 0 and b == 0)]
    if len(cand) > 4000:
        _st = len(cand) / 4000.0
        cand = [cand[int(k * _st)] for k in range(4000)]
    maps = []
    for dr, dc in cand:
        src = np.full(len(coords), -1, dtype=np.int64)
        for n, (r, c) in enumerate(coords):
            j = idx.get((r0 + (r - r0 + dr) % R, c0 + (c - c0 + dc) % C))
            if j is not None:
                src[n] = j
        if (src >= 0).sum() >= MIN_OVERLAP:
            maps.append(src)
    # the valid set is deterministic; cap the null at 199 evenly spaced draws
    # from it so runtime stays bounded while starvation is still fixed
    if len(maps) > 199:
        _st = len(maps) / 199.0
        maps = [maps[int(k * _st)] for k in range(199)]
    return maps, R, C, r0, c0


def make_field(R, C, coords, r0, c0, sigma, rng):
    f = gaussian_filter(rng.standard_normal((R, C)), sigma=sigma, mode="wrap")
    v = np.array([f[r - r0, c - c0] for r, c in coords], dtype=float)
    return (v - v.mean()) / (v.std() + 1e-12)


def calibrate_sigma(R, C, coords, r0, c0, target_I, rng, lo=0.3, hi=12.0):
    """Bisect the smoothing bandwidth so simulated Moran's I matches the section."""
    if not np.isfinite(target_I) or target_I <= 0.02:
        return lo
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        Is = [P.morans_I(make_field(R, C, coords, r0, c0, mid, rng), coords) for _ in range(3)]
        if np.nanmedian(Is) < target_I:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def zrank(v):
    r = rankdata(v).astype(float)
    return (r - r.mean()) / (r.std() + 1e-12)


def torus_test(x, y, maps):
    """x is shifted (as pipeline shifts the state axis); y stays put."""
    obs = float(zrank(x) @ zrank(y)) / len(x)
    null = []
    for src in maps:
        m = src >= 0
        if m.sum() <= MIN_OVERLAP:
            continue
        null.append(float(zrank(x[src[m]]) @ zrank(y[m])) / int(m.sum()))
    null = np.array(null)
    if not len(null):
        return obs, np.nan, np.nan, 0
    p = (np.sum(np.abs(null) >= abs(obs)) + 1) / (len(null) + 1)
    return obs, float(p), float(np.std(null, ddof=1)), len(null)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section-id", required=True); ap.add_argument("--cohort", required=True)
    ap.add_argument("--h5", required=True); ap.add_argument("--positions", required=True)
    ap.add_argument("--observed", required=True, help="results/<sid>.csv from the main pipeline")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-counts", type=int, default=500)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--tumour-q", type=float, default=0.6)
    A = ap.parse_args()

    obs_row = pd.read_csv(A.observed).iloc[0]
    I_state_obs = float(obs_row["morans_I_state"]); I_myel_obs = float(obs_row["morans_I_myeloid"])

    coords = tumour_coords(A.h5, A.positions, A.min_counts, A.min_genes, A.tumour_q)
    rng = np.random.default_rng(7)
    maps, R, C, r0, c0 = build_shift_maps(coords, rng)
    n = len(coords)
    print(f"{A.section_id}: {n} tumour spots, lattice {R}x{C}, {len(maps)} valid shifts", flush=True)
    if len(maps) < 20:
        pd.DataFrame([dict(section_id=A.section_id, cohort=A.cohort, n_spots=n,
                           n_valid_shifts=len(maps), note="too few valid shifts")]).to_csv(A.out, index=False)
        return

    sx = calibrate_sigma(R, C, coords, r0, c0, I_state_obs, rng)
    sy = calibrate_sigma(R, C, coords, r0, c0, I_myel_obs, rng)
    print(f"  bandwidths: state {sx:.2f} (target I {I_state_obs:.3f}), "
          f"myeloid {sy:.2f} (target I {I_myel_obs:.3f})", flush=True)

    rows = []
    for rep in range(NREP):
        x = make_field(R, C, coords, r0, c0, sx, rng)
        y0 = make_field(R, C, coords, r0, c0, sy, rng)
        Ix = P.morans_I(x, coords); Iy = P.morans_I(y0, coords)
        for a in ALPHAS:
            y = a * x + np.sqrt(1 - a * a) * y0
            rho, p, sd, nn = torus_test(x, y, maps)
            rows.append(dict(section_id=A.section_id, cohort=A.cohort, n_spots=n,
                             n_valid_shifts=nn, rep=rep, alpha=a,
                             sigma_x=sx, sigma_y=sy, I_x=Ix, I_y=Iy,
                             I_state_obs=I_state_obs, I_myeloid_obs=I_myel_obs,
                             rho=rho, p=p, sd_null=sd))
    pd.DataFrame(rows).to_csv(A.out, index=False)
    d = pd.DataFrame(rows)
    for a in ALPHAS:
        s = d[d.alpha == a]
        print(f"  alpha {a}: reject {100*(s.p<0.05).mean():5.1f}%  median|rho| {s.rho.abs().median():.3f}", flush=True)


if __name__ == "__main__":
    main()
