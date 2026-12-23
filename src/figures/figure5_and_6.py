"""Figures 5 and 6: robustness to analysis choices, and stratification.

Figure 5 asks whether the inflation and the sign instability survive changes to
how the state axis is defined; Figure 6 asks whether the organisation asymmetry
is driven by tissue site, contributing study, section size or patient.

    python3 src/figures/figure5_and_6.py [OUT_DIR] [DEST_DIR]
"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

OUT  = sys.argv[1] if len(sys.argv) > 1 else "out"
DEST = sys.argv[2] if len(sys.argv) > 2 else "."
DPI = 300; W = 180 / 25.4; G = 0.05; FONT = "Liberation Sans"
PANELS = os.path.join(DEST, ".panels")
os.makedirs(PANELS, exist_ok=True)

grid = pd.read_csv(os.path.join(OUT, "variants", "grid_table.csv"))
pool = pd.read_csv(os.path.join(OUT, "pooled_table.csv"))
asym = pd.read_csv(os.path.join(OUT, "asym", "asym_table.csv"))
grid = grid[grid.variant != "zscore_r3"]          # duplicate of zscore_r2
VN = {"pham_r2": "Published\nthresholds", "zscore_r2": "z-score\nring 2",
      "zscore_q50": "z-score\nmedian split"}


def base():
    return (theme_bw(base_size=10, base_family=FONT)
            + theme(axis_text=element_text(size=8, color="black"),
                    axis_title=element_text(size=9, color="black"),
                    plot_title=element_text(size=10, face="bold", ha="center"),
                    legend_text=element_text(size=8), legend_title=element_text(size=8),
                    plot_tag=element_text(size=12, face="bold"),
                    legend_key_size=8, legend_background=element_blank(),
                    legend_key=element_blank(), panel_grid_minor=element_blank(),
                    panel_border=element_rect(color="black", size=0.7),
                    strip_background=element_rect(fill="#D9D9D9", color="black", size=0.7),
                    strip_text=element_text(size=9, color="black"), plot_margin=0.004))


def render(p, w, h, name):
    f = os.path.join(PANELS, name + ".png")
    (p + theme(figure_size=(w, h), dpi=DPI)).save(f, verbose=False)
    return Image.open(f).convert("RGB")


def assemble(rows, stem):
    """Paste rendered panels onto one canvas, each row centred on the page width."""
    height_in = sum(h for h, _ in rows) + G * (len(rows) - 1)
    cv = Image.new("RGB", (round(W * DPI), round(height_in * DPI)), "white")
    y = 0.0
    for h, items in rows:
        row_w = sum(w for _, w in items) + G * (len(items) - 1)
        x = max(0.0, (W - row_w) / 2.0)
        for img, w in items:
            cv.paste(img.resize((round(w * DPI), round(h * DPI)), Image.LANCZOS),
                     (round(x * DPI), round(y * DPI)))
            x += w + G
        y += h + G
    cv.save(os.path.join(DEST, stem + ".tif"), compression="tiff_lzw", dpi=(DPI, DPI))
    cv.save(os.path.join(DEST, stem + ".png"), dpi=(DPI, DPI))
    print(stem, cv.size, "%.0f mm" % (height_in * 25.4))


def jitter(labels, order, width, seed):
    """Deterministic horizontal jitter. geom_jitter(random_state=0) is NOT
    reproducible: plotnine treats a seed of 0 as unset and uses the global RNG."""
    pos = np.array([order.index(v) + 1.0 for v in labels])
    return pos + np.random.default_rng(seed).uniform(-width, width, len(pos))


# ===================== FIGURE 5: robustness =====================
P = pool[pool.variant != "zscore_r3"].copy()
P["Variant"] = pd.Categorical(P.variant.map(VN), list(VN.values()))
Sg = P.melt(id_vars="Variant", value_vars=["pct_naive", "pct_torus"],
            var_name="Null model", value_name="pct")
Sg["Null model"] = Sg["Null model"].map({"pct_naive": "Naive", "pct_torus": "Spatial null"})
f5A = (ggplot(Sg, aes("Variant", "pct", fill="Null model"))
       + geom_col(position=position_dodge(width=0.75), width=0.7, color="black", size=0.4)
       + scale_fill_manual(values={"Naive": "#C0392B", "Spatial null": "#5B8FC9"})
       + scale_y_continuous(expand=(0, 0, 0.12, 0))
       + labs(x="", y="Sections significant (%)", title="Inflation in every variant", tag="A")
       + base() + theme(panel_grid_major_x=element_blank(), legend_position="bottom",
                        legend_title=element_blank()))

P["lo"] = P.dl_mu - 1.96 * P.dl_se
P["hi"] = P.dl_mu + 1.96 * P.dl_se
f5B = (ggplot(P, aes("dl_mu", "Variant"))
       + geom_vline(xintercept=0, color="black", size=0.5)
       + geom_errorbarh(aes(xmin="lo", xmax="hi"), height=0.18, size=0.6)
       + geom_point(size=3.0, stroke=0.3, color="black", fill="#C0392B")
       + labs(x="Pooled \u03c1 (random effects)", y="", title="Pooled effect", tag="B")
       + base() + theme(panel_grid_major_y=element_blank()))

grid = grid.copy()
grid["Variant"] = pd.Categorical(grid.variant.map(VN), list(VN.values()))
GV = grid.dropna(subset=["rho_state_nbmyeloid"]).copy()
VORD = list(VN.values())
GV["x"] = jitter(GV.Variant, VORD, 0.17, 20260103)
gm = GV.groupby("Variant", observed=True)["rho_state_nbmyeloid"].median().reset_index()
gm["x"] = [VORD.index(v) + 1.0 for v in gm.Variant]
f5C = (ggplot(GV, aes("x", "rho_state_nbmyeloid"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(aes(fill="Variant"), size=1.9, stroke=0.25, color="black")
       + geom_crossbar(gm, aes(x="x", y="rho_state_nbmyeloid", ymin="rho_state_nbmyeloid",
                               ymax="rho_state_nbmyeloid"), width=0.55, color="black", size=0.6)
       + scale_fill_hue(guide=None)
       + scale_x_continuous(breaks=[1, 2, 3], labels=VORD, limits=(0.5, 3.5))
       + labs(x="", y="Spearman \u03c1", title="Sign flips in every variant", tag="C")
       + base() + theme(panel_grid_major_x=element_blank()))

w = grid.pivot_table(index="section_id", columns="variant", values="rho_state_nbmyeloid")
w = w.dropna(subset=["pham_r2", "zscore_r2"])
r_ag, p_ag = spearmanr(w.pham_r2, w.zscore_r2)
f5D = (ggplot(w.reset_index(), aes("pham_r2", "zscore_r2"))
       + geom_hline(yintercept=0, color="#D9D9D9", size=0.4)
       + geom_vline(xintercept=0, color="#D9D9D9", size=0.4)
       + geom_abline(slope=1, intercept=0, color="black", size=0.5)
       + geom_point(size=2.3, stroke=0.3, color="black", fill="#5B8FC9")
       + annotate("text", x=w.pham_r2.min(), y=w.zscore_r2.max(),
                  label="Spearman r = %.2f" % r_ag, size=8, family=FONT, ha="left")
       + labs(x="\u03c1, published thresholds", y="\u03c1, z-score ring 2",
              title="Variants agree per section", tag="D") + base())

assemble([(2.55, [(render(f5A, 2.60, 2.55, "f5a"), 2.60),
                  (render(f5B, 4.32, 2.55, "f5b"), 4.32)]),
          (2.50, [(render(f5C, 3.45, 2.50, "f5c"), 3.45),
                  (render(f5D, 3.47, 2.50, "f5d"), 3.47)])], "Figure5")

# ===================== FIGURE 6: stratification =====================
A = asym.copy()
A["Site"] = A.tissue_site.map({"CNS": "CNS", "nonCNS": "Non-CNS"})
u = mannwhitneyu(A[A.Site == "Non-CNS"].z_difference, A[A.Site == "CNS"].z_difference)
SORD = ["CNS", "Non-CNS"]
A["x_site"] = jitter(A.Site, SORD, 0.16, 20260104)
amed = A.groupby("Site", observed=True)["z_difference"].median().reset_index()
amed["x_site"] = [SORD.index(v) + 1.0 for v in amed.Site]
top = A.z_difference.max()
f6A = (ggplot(A, aes("x_site", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(aes(fill="Site"), size=2.2, stroke=0.3, color="black")
       + geom_crossbar(amed, aes(x="x_site", y="z_difference", ymin="z_difference",
                                 ymax="z_difference"), width=0.5, color="black", size=0.6)
       + scale_fill_manual(values={"CNS": "#E8A33D", "Non-CNS": "#5B8FC9"}, guide=None)
       + annotate("segment", x=1, xend=2, y=top * 1.10, yend=top * 1.10, color="black", size=0.6)
       + annotate("text", x=1.5, y=top * 1.20, label="p = %.3f" % u.pvalue, size=8, family=FONT)
       + scale_y_continuous(expand=(0.05, 0, 0.20, 0))
       + scale_x_continuous(breaks=[1, 2], labels=SORD, limits=(0.5, 2.5))
       + labs(x="", y="z difference (myeloid \u2212 state)", title="Weaker in CNS", tag="A")
       + base() + theme(panel_grid_major_x=element_blank()))

CORD = sorted(A.cohort.unique())
A["x_coh"] = jitter(A.cohort, CORD, 0.16, 20260105)
cmed = A.groupby("cohort", observed=True)["z_difference"].median().reset_index()
cmed["x_coh"] = [CORD.index(v) + 1.0 for v in cmed.cohort]
f6B = (ggplot(A, aes("x_coh", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(aes(fill="cohort"), size=2.0, stroke=0.3, color="black")
       + geom_crossbar(cmed, aes(x="x_coh", y="z_difference", ymin="z_difference",
                                 ymax="z_difference"), width=0.5, color="black", size=0.6)
       + scale_fill_hue(guide=None)
       + scale_x_continuous(breaks=list(range(1, len(CORD) + 1)), labels=CORD,
                            limits=(0.5, len(CORD) + 0.5))
       + labs(x="", y="z difference", title="Consistent across studies", tag="B")
       + base() + theme(axis_text_x=element_text(rotation=45, ha="right"),
                        panel_grid_major_x=element_blank()))

r_sz, p_sz = spearmanr(A.n_tumour_spots, A.z_difference)
f6C = (ggplot(A, aes("n_tumour_spots", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(size=2.3, stroke=0.3, color="black", fill="#5B8FC9")
       + annotate("text", x=A.n_tumour_spots.min(), y=A.z_difference.max(),
                  label="Spearman r = %.2f, p = %.2f" % (r_sz, p_sz),
                  size=8, family=FONT, ha="left")
       + labs(x="Tumour spots (n)", y="z difference",
              title="Not driven by section size", tag="C") + base())

rep = A[A.patient_id.isin(A.patient_id[A.patient_id.duplicated()].unique())].copy()
f6D = (ggplot(rep, aes("patient_id", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_line(aes(group="patient_id"), color="#BDBDBD", size=0.5)
       + geom_point(aes(fill="patient_id"), size=2.8, stroke=0.3, color="black")
       + scale_fill_hue(guide=None)
       + labs(x="", y="z difference", title="Replicates agree", tag="D")
       + base() + theme(panel_grid_major_x=element_blank()))

assemble([(2.55, [(render(f6A, 2.30, 2.55, "f6a"), 2.30),
                  (render(f6B, 2.30, 2.55, "f6b"), 2.30),
                  (render(f6C, 2.37, 2.55, "f6c"), 2.37)]),
          (2.50, [(render(f6D, 2.60, 2.50, "f6d"), 2.60)])], "Figure6")

print("\nCNS median z_diff:", round(A[A.Site == "CNS"].z_difference.median(), 2),
      "| Non-CNS:", round(A[A.Site == "Non-CNS"].z_difference.median(), 2),
      "| MWU p =", round(u.pvalue, 4))
print("size vs z_diff: r =", round(r_sz, 3), "p =", round(p_sz, 3))
print("variant agreement r =", round(r_ag, 3))
print("replicate patients:", list(rep.patient_id.unique()))
