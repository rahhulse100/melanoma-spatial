"""Figures 1 and 4: cohort assembly and validation, and the application.

Figure 1 shows how 29 sections were selected and that the pipeline recovers
known spatial structure; Figure 4 applies the calibrated null to the state and
myeloid association in those sections.

    python3 src/figures/figure1_and_4.py [OUT_DIR] [DEST_DIR]
"""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

OUT  = sys.argv[1] if len(sys.argv) > 1 else "out"
DEST = sys.argv[2] if len(sys.argv) > 2 else "."
W = 180 / 25.4
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 10,
    "axes.titlesize": 10, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "savefig.bbox": "standard", "savefig.dpi": 300,
    "lines.linewidth": 2.0, "axes.linewidth": 1.0,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 1.0, "ytick.major.width": 1.0,
    "xtick.color": "black", "ytick.color": "black",
    "axes.labelcolor": "black", "axes.edgecolor": "black", "text.color": "black",
    "grid.color": "#D9D9D9", "grid.linewidth": 0.8, "axes.grid": True, "axes.axisbelow": True,
})
SM = 8

def plab(ax, L, dx=-0.20, dy=1.04):
    ax.text(dx, dy, f"{L}", transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="bottom", ha="left", color="black")

def to_rgb_tiff(path):
    im = Image.open(path); bg = Image.new("RGB", im.size, "white")
    bg.paste(im, mask=im.split()[-1] if im.mode == "RGBA" else None)
    bg.save(path, compression="tiff_lzw", dpi=(300, 300))
    return Image.open(path).mode, round(os.path.getsize(path)/1e6, 2)

sec  = pd.read_csv(os.path.join(OUT, "main", "section_table.csv"))
# section_table holds every section attempted. Two GSE320041 sections are Visium HD
# square-bin grids that the grid check rejects, and they carry no measurements; drop
# them so the cohort panels agree with the 29 analysed sections the screening panel
# reports.
if "status" in sec.columns:
    sec = sec[sec.status.isna()].reset_index(drop=True)
grid = pd.read_csv(os.path.join(OUT, "variants", "grid_table.csv"))
pur  = pd.read_csv(os.path.join(OUT, "purity", "purity_table.csv"))
rad  = pd.read_csv(os.path.join(OUT, "radius", "radius_table.csv"))
ctl  = pd.read_csv(os.path.join(OUT, "control", "control_table.csv"))
pham = grid[grid.variant == "pham_r2"]
COH = {"GSE250636":"#1F77B4","GSE271422":"#FF7F0E","GSE316760":"#2CA02C","GSE320041":"#D62728"}

# ================= FIGURE 1 =================
fig = plt.figure(figsize=(W, 5.1))
gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.42, left=0.175, right=0.985, top=0.945, bottom=0.145)

axA = fig.add_subplot(gs[0, 0])
steps = ["screened", "human melanoma", "has coordinates", "patient tumor", "analyzed"]
labs  = ["58 series", "58 series", "5 series", "4 studies", "29 sections"]
y = np.arange(len(steps))[::-1]
axA.barh(y, [1]*len(y), color="#CFD8DC", edgecolor="black", linewidth=0.8, height=0.74)
for yi, l in zip(y, labs): axA.text(0.5, yi, l, ha="center", va="center", fontsize=SM)
axA.set_yticks(y); axA.set_yticklabels(steps, fontsize=SM); axA.set_xticks([]); axA.set_xlim(0, 1)
axA.set_ylim(-0.6, len(steps)-0.4); axA.grid(False); plab(axA, "A", dx=-0.72); axA.set_title("Screening", **dict(fontsize=10, fontweight="bold", pad=5))

axB = fig.add_subplot(gs[0, 1])
cnt = sec.cohort.value_counts().reindex(list(COH))
axB.bar(range(len(cnt)), cnt.values, color=[COH[c] for c in cnt.index], edgecolor="black", linewidth=0.8)
for i, v in enumerate(cnt.values): axB.text(i, v + 0.4, str(v), ha="center", fontsize=SM)
axB.set_xticks(range(len(cnt))); axB.set_xticklabels([c[3:] for c in cnt.index], rotation=45, ha="right")
axB.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
axB.set_ylabel("Sections (n)"); axB.margins(y=0.24); axB.grid(axis="x", visible=False); plab(axB, "B", dx=-0.32); axB.set_title("Cohort composition", **dict(fontsize=10, fontweight="bold", pad=5))

axC = fig.add_subplot(gs[0, 2])
for c, g in sec.groupby("cohort"):
    axC.scatter(g.n_spots_qc, g.median_counts/1000, s=24, color=COH.get(c, "gray"),
                edgecolor="black", linewidth=0.5, zorder=3)
axC.set_xlabel("Spots after QC"); axC.set_ylabel("Counts per spot (k)"); axC.margins(0.14)
plab(axC, "C", dx=-0.34); axC.set_title("Depth and size", **dict(fontsize=10, fontweight="bold", pad=5))

axD = fig.add_subplot(gs[1, 0])
k = pham.dropna(subset=["morans_I_keratin_poscontrol"]).copy(); prim = k.cohort == "GSE316760"
rng = np.random.default_rng(0)
axD.scatter(k.loc[~prim, "morans_I_keratin_poscontrol"], rng.normal(0, 0.05, (~prim).sum()),
            s=24, color="#9E9E9E", edgecolor="black", linewidth=0.4, zorder=3)
axD.scatter(k.loc[prim, "morans_I_keratin_poscontrol"], [0, 0], s=56, color="#2CA02C",
            marker="D", edgecolor="black", linewidth=0.7, zorder=5)
axD.annotate("Primary cutaneous", xy=(0.52, 0.03), xytext=(0.04, 0.175), fontsize=SM,
             arrowprops=dict(arrowstyle="-", lw=1.0, color="black"))
axD.text(0.02, -0.175, "Metastatic", fontsize=SM)
axD.axvline(0, color="black", lw=1.0, zorder=2)
axD.set_xlabel("Moran's $I$, keratinocyte"); axD.set_yticks([]); axD.set_ylim(-0.22, 0.24)
axD.margins(x=0.14); axD.grid(axis="y", visible=False); plab(axD, "D", dx=-0.20); axD.set_title("Positive controls", **dict(fontsize=10, fontweight="bold", pad=5))

axE = fig.add_subplot(gs[1, 1:])
feat = {"Kera.\n(all)": ctl.I_kera_all.dropna().values,
        "Lineage": pur.morans_I_lineage_purityproxy.dropna().values,
        "Myeloid": pur.morans_I_myeloid.dropna().values,
        "Depth": pur.morans_I_logcounts.dropna().values,
        "Stroma\n(all)": ctl.I_stroma_all.dropna().values}
pos = np.arange(len(feat))
for i, (nm, v) in enumerate(feat.items()):
    axE.scatter(np.full(len(v), i) + rng.normal(0, 0.075, len(v)), v, s=20, color="#9E9E9E",
                edgecolor="black", linewidth=0.4, zorder=3)
    axE.hlines(np.median(v), i-0.3, i+0.3, color="#D62728", lw=2.5, zorder=4)
axE.set_xticks(pos); axE.set_xticklabels(list(feat)); axE.set_xlim(-0.6, len(feat)-0.4)
axE.set_ylabel("Moran's $I$"); axE.margins(y=0.14); axE.grid(axis="x", visible=False)
plab(axE, "E", dx=-0.115); axE.set_title("Autocorrelation by feature", **dict(fontsize=10, fontweight="bold", pad=5))

handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=kk, markersize=6,
                      markeredgecolor="black", markeredgewidth=0.5) for kk, v in COH.items()]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=True, fancybox=False,
           edgecolor="black", fontsize=SM, bbox_to_anchor=(0.5, 0.008))
fig.savefig(os.path.join(DEST, "Figure1.tif"), bbox_inches=None, dpi=300)
plt.close(fig); print("Figure1", to_rgb_tiff(os.path.join(DEST, "Figure1.tif")))

# ================= FIGURE 4 =================
f3 = plt.figure(figsize=(W, 5.0))
g3 = f3.add_gridspec(2, 3, hspace=0.40, wspace=0.42, left=0.115, right=0.975, top=0.945, bottom=0.115)

ax = f3.add_subplot(g3[0, :2])
s = sec.dropna(subset=["rho_state_nbmyeloid"]).sort_values("rho_state_nbmyeloid").reset_index(drop=True)
ax.scatter(s.rho_state_nbmyeloid, range(len(s)), s=28, color=[COH.get(c, "gray") for c in s.cohort],
           edgecolor="black", linewidth=0.5, zorder=4)
ax.axvline(0, color="black", lw=1.0, zorder=2); med = s.rho_state_nbmyeloid.median()
ax.axvline(med, color="#D62728", lw=2.0, ls="--", zorder=3)
ax.annotate(f"Median = {med:.3f}", xy=(med, 3), xytext=(-0.46, 6.5), fontsize=SM,
            arrowprops=dict(arrowstyle="->", lw=1.0, color="black"))
ax.set_xlabel("Spearman $\\rho$ (state vs neighborhood myeloid)")
ax.set_yticks([]); ax.set_ylabel("Sections"); ax.margins(0.06); ax.grid(axis="y", visible=False)
plab(ax, "A", dx=-0.075); ax.set_title("Per-section association", **dict(fontsize=10, fontweight="bold", pad=5))

ax = f3.add_subplot(g3[0, 2])
d = sec.dropna(subset=["p_naive", "p_torus_shift"]).copy()
d["ln"] = np.clip(-np.log10(d.p_naive.clip(lower=1e-300)), 0, 20)
d["ls"] = np.clip(-np.log10(d.p_torus_shift.clip(lower=1e-300)), 0, 20)
for _, r in d.iterrows(): ax.plot([0, 1], [r.ln, r.ls], color="#BDBDBD", lw=1.0, zorder=2)
ax.scatter(np.zeros(len(d)), d.ln, s=24, color="#D62728", edgecolor="black", linewidth=0.5, zorder=4)
ax.scatter(np.ones(len(d)), d.ls, s=24, color="#1F77B4", edgecolor="black", linewidth=0.5, zorder=4)
ax.axhline(-np.log10(0.05), color="black", lw=1.0, ls=":", zorder=3)
ax.text(1.12, -np.log10(0.05) + 1.1, "$p$ = 0.05", fontsize=SM)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Naive", "Spatial\nnull"]); ax.set_xlim(-0.42, 1.80)
ax.set_ylabel("$-\\log_{10}\\,p$ (capped at 20)"); ax.grid(axis="x", visible=False)
plab(ax, "B", dx=-0.42); ax.set_title("Naive against spatial null", **dict(fontsize=10, fontweight="bold", pad=5))

ax = f3.add_subplot(g3[1, 0])
pr = pur.dropna(subset=["rho_raw", "rho_purity_adjusted"])
flip = np.sign(pr.rho_raw) != np.sign(pr.rho_purity_adjusted)
ax.scatter(pr.loc[~flip, "rho_raw"], pr.loc[~flip, "rho_purity_adjusted"], s=24, color="#9E9E9E",
           edgecolor="black", linewidth=0.4, zorder=3)
ax.scatter(pr.loc[flip, "rho_raw"], pr.loc[flip, "rho_purity_adjusted"], s=40, color="#D62728",
           edgecolor="black", linewidth=0.6, zorder=5)
lim = [-0.72, 0.42]; ax.plot(lim, lim, color="black", lw=1.0, zorder=2); ax.set_xlim(lim); ax.set_ylim(lim)
w = pr.loc[pr.rho_raw.idxmin()]
ax.annotate("$r$ = 0.91", xy=(w.rho_raw, w.rho_purity_adjusted), xytext=(-0.66, 0.30),
            fontsize=SM, arrowprops=dict(arrowstyle="->", lw=1.0, color="black"))
ax.set_xlabel("$\\rho$ unadjusted"); ax.set_ylabel("$\\rho$ purity-adjusted"); plab(ax, "C", dx=-0.38); ax.set_title("Purity adjustment", **dict(fontsize=10, fontweight="bold", pad=5))

ax = f3.add_subplot(g3[1, 1:])
rr = rad.groupby("radius_um").apply(lambda x: pd.Series({
    "naive": (x.p_naive < 0.05).sum()/x.p_naive.notna().sum()*100,
    "spatial": (x.p_torus_shift < 0.05).sum()/x.p_torus_shift.notna().sum()*100})).reset_index()
ax.plot(rr.radius_um, rr.naive, "o-", color="#D62728", lw=2.0, ms=7, mec="black", mew=0.6, label="Naive", zorder=4)
ax.plot(rr.radius_um, rr.spatial, "s-", color="#1F77B4", lw=2.0, ms=7, mec="black", mew=0.6, label="Spatial null", zorder=4)
ax.set_xlabel("Neighborhood radius (µm)"); ax.set_ylabel("Sections significant (%)")
ax.set_xlim(70, 430); ax.margins(y=0.22)
ax.legend(frameon=True, fancybox=False, edgecolor="black", fontsize=SM, loc="center right")
plab(ax, "D", dx=-0.095); ax.set_title("Inflation against radius", **dict(fontsize=10, fontweight="bold", pad=5))

f3.savefig(os.path.join(DEST, "Figure4.tif"), bbox_inches=None, dpi=300)
plt.close(f3); print("Figure4", to_rgb_tiff(os.path.join(DEST, "Figure4.tif")))

for stem in ("Figure1", "Figure4"):
    t = os.path.join(DEST, stem + ".tif")
    Image.open(t).convert("RGB").save(os.path.join(DEST, stem + ".png"), dpi=(300, 300))
