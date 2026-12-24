"""Figure 2: tumor state and myeloid neighborhood on registered histology.

Draws two sections chosen by a rule frozen before any overlay was viewed
(results/liu-revision/2026-12-24/he_selection_frozen.json). Styling follows
figure1_and_4.py so the panel grammar matches the rest of the deck.

    python3 src/figures/figure2_tissue.py [CACHE_DIR] [DEST_DIR]
"""
import os, sys, gzip, io, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import scanpy as sc
from pipeline import SEL, MELD, DEDIF, MYEL, zs, morans_I, load_section
from pipeline2_enum import neighbourhood_mean
from scipy.stats import spearmanr

CACHE = sys.argv[1] if len(sys.argv) > 1 else "cache"
DEST  = sys.argv[2] if len(sys.argv) > 2 else "."
W = 180 / 25.4
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 10,
    "axes.titlesize": 10, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "savefig.bbox": "standard", "savefig.dpi": 300,
    "axes.linewidth": 1.0, "axes.edgecolor": "black", "text.color": "black",
    "axes.grid": False,
})

def plab(ax, L, dx=-0.155, dy=1.02):
    ax.text(dx, dy, f"{L}", transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="bottom", ha="left", color="black")

TITLE = dict(fontsize=10, fontweight="bold", pad=5)
SECTIONS = [("GSM9459774", "mel2", "GSE316760"), ("GSM9532660", "WU1609", "GSE320041")]
TUMOUR_Q, RINGS, MIN_COUNTS, MIN_GENES = 0.6, 2, 500, 250
HEX2 = [(-1,-1),(-1,1),(0,-2),(0,2),(1,-1),(1,1),(-2,-2),(-2,0),(-2,2),(0,-4),(0,4),
        (2,-2),(2,0),(2,2),(-1,-3),(-1,3),(1,-3),(1,3)]

def load_img(p):
    with gzip.open(p) as f:
        return np.asarray(Image.open(io.BytesIO(f.read())).convert("RGB"))

D = {}
for sid, tag, series in SECTIONS:
    a = load_section(f"{CACHE}/{sid}_{tag}_filtered_feature_bc_matrix.h5",
                     f"{CACHE}/{sid}_{tag}_tissue_positions.csv.gz")
    sc.pp.filter_cells(a, min_counts=MIN_COUNTS); sc.pp.filter_cells(a, min_genes=MIN_GENES)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    for nm, g in [("sel",SEL),("meld",MELD),("dedif",DEDIF),("myel",MYEL)]:
        sc.tl.score_genes(a, [x for x in g if x in a.var_names], score_name=nm)
    o = a.obs
    t = (o["sel"] > o["sel"].quantile(TUMOUR_Q)).values
    axis = zs(o.loc[t,"meld"].values) - zs(o.loc[t,"dedif"].values)
    coords = [(int(r), int(c)) for r, c in zip(o.loc[t,"array_row"], o.loc[t,"array_col"])]
    allc = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(o["array_row"], o["array_col"]))}
    nb = neighbourhood_mean(o["myel"].values, coords, allc, RINGS)
    with gzip.open(f"{CACHE}/{sid}_{tag}_scalefactors_json.json.gz") as f: sf = json.load(f)
    P = pd.read_csv(f"{CACHE}/{sid}_{tag}_tissue_positions.csv.gz")
    if "barcode" not in P.columns:
        P.columns = ["barcode","in_tissue","array_row","array_col",
                     "pxl_row_in_fullres","pxl_col_in_fullres"]
    rho = float(spearmanr(axis, nb).statistic)
    D[sid] = dict(tag=tag, series=series, obs=o, t=t, axis=axis, nb=nb, sf=sf, rho=rho,
                  P=P.set_index("barcode"), img=load_img(f"{CACHE}/{sid}_{tag}_tissue_hires_image.png.gz"),
                  I_state=float(morans_I(axis, coords)),
                  I_myel=float(morans_I(o.loc[t,"myel"].values, coords)))
    print(f"{sid}: {int(t.sum())} tumor spots, I_state {D[sid]['I_state']:.4f}, "
          f"I_myeloid {D[sid]['I_myel']:.4f}, rho {rho:+.3f}", flush=True)

LA = float(np.percentile(np.abs(np.concatenate([D[s]["axis"] for s,_,_ in SECTIONS])), 98))
LM = float(np.percentile(np.abs(np.concatenate([D[s]["obs"]["myel"].values for s,_,_ in SECTIONS])), 98))
LN = float(np.percentile(np.abs(np.concatenate([D[s]["nb"][np.isfinite(D[s]["nb"])] for s,_,_ in SECTIONS])), 98))

# Shows: Tumor state and myeloid neighborhood on registered histology. Two rows, one section each
#   (GSM9459774 mel2 at the cohort median Moran gap; GSM9532660 WU1609 at the lower quartile);
#   columns are histology, state score, myeloid score and 2-ring neighborhood myeloid. Spot-level
#   Spearman rho is -0.217 in mel2 and +0.043 in WU1609.
# Methods:
# 1. Counts, positions, histology and scale factors from GEO for the two sections chosen by a rule
#    frozen before any overlay was viewed.
# 2. Spots filtered at 500 counts and 250 genes, normalized to 1e4 and log1p, scored with the
#    paper's own gene sets; tumor spots are the top 40% of the melanocytic selection score.
# 3. State score is z(melanocytic) - z(dedifferentiated); zero is the section mean.
# 4. Neighborhood myeloid is the mean myeloid score over the 18 spots within two hexagonal rings.
# 5. Spot centers from pxl_row/col_in_fullres times the deposited tissue_hires_scalef.
# 6. Color limits symmetric, shared between rows, at the pooled 98th percentile of absolute value.
fig, axes = plt.subplots(2, 4, figsize=(W, W * 0.545))
fig.subplots_adjust(left=0.040, right=0.900, top=0.930, bottom=0.015, wspace=0.17, hspace=0.07)
TAGS = [["A","B","C","D"], ["E","F","G","H"]]
COLS = ["Native histology", "State score", "Myeloid score", "Myeloid, 2 rings"]

for i, (sid, tag, series) in enumerate(SECTIONS):
    d = D[sid]; sf = d["sf"]; k = sf["tissue_hires_scalef"]; P = d["P"]; img = d["img"]
    o, t = d["obs"], d["t"]
    on = P[P.in_tissue == 1]
    x0, x1 = (on.pxl_col_in_fullres*k).min(), (on.pxl_col_in_fullres*k).max()
    y0, y1 = (on.pxl_row_in_fullres*k).min(), (on.pxl_row_in_fullres*k).max()
    mg = 0.04*max(x1-x0, y1-y0); crop = (x0-mg, x1+mg, y1+mg, y0-mg)
    def xy(b):
        q = P.loc[b]; return q.pxl_col_in_fullres.values*k, q.pxl_row_in_fullres.values*k
    xa, ya = xy(o.index); xt, yt = xy(o.index[t])
    sd = sf["spot_diameter_fullres"]*k
    S = max(1.5, (sd*(W/4)*300/max(x1-x0, 1))**2 * 0.040)

    for j, (ttl, dat, cmap, lim) in enumerate([
            (COLS[0], None, None, None),
            (COLS[1], (xt, yt, d["axis"]), "RdBu_r", LA),
            (COLS[2], (xa, ya, o["myel"].values), "PuOr_r", LM),
            (COLS[3], (xt, yt, d["nb"]), "PuOr_r", LN)]):
        ax = axes[i, j]
        ax.imshow(img, interpolation="bilinear")
        if dat is not None:
            xx, yy, vv = dat; ok = np.isfinite(vv)
            ax.scatter(xx[~ok], yy[~ok], s=S, c="none", edgecolors="#8C8C8C", linewidths=0.18)
            sc_ = ax.scatter(xx[ok], yy[ok], s=S, c=vv[ok], cmap=cmap, vmin=-lim, vmax=lim,
                             linewidths=0, alpha=0.95)
            cax = ax.inset_axes([1.03, 0.08, 0.034, 0.40])
            cb = fig.colorbar(sc_, cax=cax); cb.ax.tick_params(labelsize=7, length=2)
            cb.outline.set_linewidth(0.6)
        ax.set_xlim(crop[0], crop[1]); ax.set_ylim(crop[2], crop[3])
        ax.set_xticks([]); ax.set_yticks([])
        if i == 0:
            ax.set_title(ttl, **TITLE)
        plab(ax, TAGS[i][j])
        if j == 0:
            ax.text(0.035, 0.965, f"{sid}\n{tag} · {series}\n{int(t.sum())} tumor spots",
                    transform=ax.transAxes, fontsize=7, va="top", ha="left", linespacing=1.4,
                    bbox=dict(fc="white", ec="none", alpha=0.85, pad=2.0))
            bx = crop[0] + 0.06*(crop[1]-crop[0]); by = crop[2] - 0.055*(crop[2]-crop[3])
            ax.plot([bx, bx + sd*(500/55.0)], [by, by], lw=2.0, c="black", solid_capstyle="butt")
            ax.text(bx, by - 0.025*(crop[2]-crop[3]), "500 µm", fontsize=7, va="bottom")
        if j == 3:
            ax.text(0.975, 0.965, f"ρ = {d['rho']:+.3f}", transform=ax.transAxes, fontsize=7,
                    ha="right", va="top", bbox=dict(fc="white", ec="none", alpha=0.85, pad=2.0))
        if i == 0 and j == 3:
            ins = ax.inset_axes([0.025, 0.045, 0.30, 0.30])
            rc = {(int(r), int(c)) for r, c in zip(o.loc[t,"array_row"], o.loc[t,"array_col"])}
            allrc = {(int(r), int(c)): b for b, r, c in zip(o.index, o["array_row"], o["array_col"])}
            ctr = sorted(rc, key=lambda p: (sum((p[0]+dr, p[1]+dc) in allrc for dr, dc in HEX2), -p[0]))[-1]
            nbrc = [(ctr[0]+dr, ctr[1]+dc) for dr, dc in HEX2 if (ctr[0]+dr, ctr[1]+dc) in allrc]
            cq = P.loc[allrc[ctr]]; cx, cy = cq.pxl_col_in_fullres*k, cq.pxl_row_in_fullres*k
            nq = P.loc[[allrc[p] for p in nbrc]]
            ins.imshow(img, interpolation="bilinear")
            ins.scatter(nq.pxl_col_in_fullres*k, nq.pxl_row_in_fullres*k, s=16,
                        facecolors="none", edgecolors="#1A1A1A", linewidths=0.8)
            ins.scatter([cx], [cy], s=20, c="#D62728", linewidths=0, zorder=5)
            pad = sd*5.4
            ins.set_xlim(cx-pad, cx+pad); ins.set_ylim(cy+pad, cy-pad)
            ins.set_xticks([]); ins.set_yticks([])
            for sp in ins.spines.values(): sp.set_linewidth(1.0); sp.set_color("#1A1A1A")

out = os.path.join(DEST, "Figure2.png")
fig.savefig(out, dpi=300)
plt.close(fig)
print("wrote", out)
