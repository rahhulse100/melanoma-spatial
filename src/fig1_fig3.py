#!/usr/bin/env python3
import glob as _glob, os, pathlib
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = check_figure = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps","outside","cut","small","on_data"), ())

import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figure_style(sizes=(9, 8, 7))

sec = pd.read_csv("results/section_table.csv")
grid = pd.read_csv("results2/grid_table.csv")
pur = pd.read_csv("results5/purity_table.csv")
rad = pd.read_csv("results4/radius_table.csv")
pham = grid[grid.variant == "pham_r2"]
COH = {"GSE250636": "#4C72B0", "GSE271422": "#DD8452", "GSE316760": "#55A868", "GSE320041": "#C44E52"}

# ---------------- Figure 1: assembly and validation ----------------
fig = plt.figure(figsize=(7.2, 5.4))
gs = fig.add_gridspec(2, 3, hspace=0.55, wspace=0.42)

axA = fig.add_subplot(gs[0, 0])
steps = ["GEO series\nscreened", "melanoma spatial,\nhuman", "per-sample matrix\n+ coordinates", "patient tumour,\nnot model", "analysed"]
vals = [58, 58, 5, 4, 29]
labs = ["58 series", "58 series", "5 series", "4 studies", "29 sections"]
y = np.arange(len(steps))[::-1]
axA.barh(y, [1]*len(y), color="#D9D9D9", height=0.6)
for yi, l in zip(y, labs):
    axA.text(0.5, yi, l, ha="center", va="center", fontsize=7)
axA.set_yticks(y); axA.set_yticklabels(steps, fontsize=7)
axA.set_xticks([]); axA.set_xlim(0, 1); set_frame(axA, "none")
axA.set_title("Screening", loc="left")
panel_letter(axA, "a", dx=-0.55)

axB = fig.add_subplot(gs[0, 1])
cnt = sec.cohort.value_counts().reindex(list(COH))
axB.bar(range(len(cnt)), cnt.values, color=[COH[c] for c in cnt.index])
axB.set_xticks(range(len(cnt))); axB.set_xticklabels([c.replace("GSE", "") for c in cnt.index], rotation=45, ha="right")
axB.set_ylabel("sections"); axB.set_xlabel("study (GSE)")
axB.set_title("Sections per study", loc="left"); axB.margins(y=0.12)
panel_letter(axB, "b")

axC = fig.add_subplot(gs[0, 2])
for c, g in sec.groupby("cohort"):
    axC.scatter(g.n_spots_qc, g.median_counts, s=16, color=COH.get(c, "grey"), label=c.replace("GSE", ""), alpha=0.85)
axC.set_xlabel("spots after QC"); axC.set_ylabel("median counts per spot")
axC.set_title("Depth and size", loc="left"); axC.margins(0.08)
axC.legend(fontsize=7, loc="upper left")
panel_letter(axC, "c")

axD = fig.add_subplot(gs[1, 0])
k = pham.dropna(subset=["morans_I_keratin_poscontrol"]).sort_values("morans_I_keratin_poscontrol")
axD.scatter(k.morans_I_keratin_poscontrol, range(len(k)), s=14,
            color=[COH.get(c, "grey") for c in k.cohort])
axD.axvline(0, color="#6B6B6B", lw=0.8)
axD.set_xlabel("Moran's $I$, keratinocyte score"); axD.set_yticks([])
axD.set_title("Positive control", loc="left"); axD.margins(0.08)
panel_letter(axD, "d", dx=-0.12)

axE = fig.add_subplot(gs[1, 1:])
feat = {"keratinocyte\n(control)": pham.morans_I_keratin_poscontrol.dropna(),
        "tumour lineage\n(composition)": pur.morans_I_lineage_purityproxy.dropna(),
        "myeloid": pur.morans_I_myeloid.dropna(),
        "sequencing depth": pur.morans_I_logcounts.dropna()}
try:
    strip_with_median(axE, list(feat), [v.values for v in feat.values()])
except NameError:
    for i, (nm, v) in enumerate(feat.items()):
        axE.scatter(np.full(len(v), i) + np.random.default_rng(0).normal(0, .07, len(v)), v, s=10, alpha=.55, color="#4C72B0")
        axE.plot([i-.22, i+.22], [np.median(v)]*2, color="black", lw=2)
    axE.set_xticks(range(len(feat))); axE.set_xticklabels(list(feat), fontsize=7)
axE.set_ylabel("Moran's $I$")
axE.set_title("Sequencing depth is the most spatially structured feature", loc="left")
axE.margins(y=0.1)
panel_letter(axE, "e", dx=-0.09)

fig.savefig("figures/figure1.png")
print("FIG1"); check_figure(fig, "figures/figure1.png", final_width_in=7.2, min_pt=7)
plt.close(fig)
