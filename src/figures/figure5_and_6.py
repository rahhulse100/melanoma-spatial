import os, glob, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
DPI = 300; W = 180/25.4; G = 0.05; FONT = "Liberation Sans"
os.makedirs(".panels", exist_ok=True)

grid = pd.read_csv("tab2/results2/grid_table.csv")
pool = pd.read_csv("tab2/results2/pooled_table.csv")
asym = pd.read_csv("tab2/results3/asym_table.csv")
rad  = pd.read_csv("tab2/results4/radius_table.csv")
grid = grid[grid.variant != "zscore_r3"]          # duplicate of zscore_r2
VN = {"pham_r2": "Published\nthresholds", "zscore_r2": "z-score\nring 2", "zscore_q50": "z-score\nmedian split"}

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

def render(p, w, h, n):
    f = f".panels/{n}.png"
    (p + theme(figure_size=(w, h), dpi=DPI)).save(f, verbose=False)
    return Image.open(f).convert("RGB")

def assemble(rows, stem):
    Hin = sum(h for h, _ in rows) + G*(len(rows)-1)
    cv = Image.new("RGB", (round(W*DPI), round(Hin*DPI)), "white"); y = 0.0
    for h, items in rows:
        x = 0.0
        for img, w in items:
            cv.paste(img.resize((round(w*DPI), round(h*DPI)), Image.LANCZOS),
                     (round(x*DPI), round(y*DPI))); x += w + G
        y += h + G
    cv.save(f"{stem}.tif", compression="tiff_lzw", dpi=(DPI, DPI))
    cv.save(f"{stem}.png", dpi=(DPI, DPI))
    os.makedirs(".cache", exist_ok=True)
    cv.resize((cv.width//3, cv.height//3), Image.LANCZOS).save(f".cache/{stem}.png")
    print(stem, cv.size, round(cv.width/W, 1), "px/in", f"{Hin*25.4:.0f} mm")

# ========== FIGURE 4 ==========
P = pool[pool.variant != "zscore_r3"].copy()
P["Variant"] = pd.Categorical(P.variant.map(VN), list(VN.values()))
Sg = P.melt(id_vars="Variant", value_vars=["pct_naive", "pct_torus"],
            var_name="Null model", value_name="pct")
Sg["Null model"] = Sg["Null model"].map({"pct_naive": "Naive", "pct_torus": "Spatial null"})
f4A = (ggplot(Sg, aes("Variant", "pct", fill="Null model"))
       + geom_col(position=position_dodge(width=0.75), width=0.7, color="black", size=0.4)
       + scale_fill_manual(values={"Naive": "#C0392B", "Spatial null": "#5B8FC9"})
       + scale_y_continuous(expand=(0, 0, 0.12, 0))
       + labs(x="", y="Sections significant (%)", title="Inflation in every variant", tag="A")
       + base() + theme(panel_grid_major_x=element_blank(), legend_position="bottom",
                        legend_title=element_blank()))

P["lo"] = P.dl_mu - 1.96*P.dl_se; P["hi"] = P.dl_mu + 1.96*P.dl_se
f4B = (ggplot(P, aes("dl_mu", "Variant"))
       + geom_vline(xintercept=0, color="black", size=0.5)
       + geom_errorbarh(aes(xmin="lo", xmax="hi"), height=0.18, size=0.6)
       + geom_point(size=3.0, stroke=0.3, color="black", fill="#C0392B")
       + labs(x="Pooled ρ (random effects)", y="", title="Pooled effect", tag="B")
       + base() + theme(panel_grid_major_y=element_blank()))

grid["Variant"] = pd.Categorical(grid.variant.map(VN), list(VN.values()))
gm = grid.groupby("Variant", observed=True)["rho_state_nbmyeloid"].median().reset_index()
f4C = (ggplot(grid.dropna(subset=["rho_state_nbmyeloid"]), aes("Variant", "rho_state_nbmyeloid"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_jitter(aes(fill="Variant"), width=0.17, height=0, size=1.9, stroke=0.25,
                     color="black", random_state=0)
       + geom_crossbar(gm, aes(y="rho_state_nbmyeloid", ymin="rho_state_nbmyeloid",
                               ymax="rho_state_nbmyeloid"), width=0.55, color="black", size=0.6)
       + scale_fill_hue(guide=None)
       + labs(x="", y="Spearman ρ", title="Sign flips in every variant", tag="C")
       + base() + theme(panel_grid_major_x=element_blank()))

w = grid.pivot_table(index="section_id", columns="variant", values="rho_state_nbmyeloid")
w = w.dropna(subset=["pham_r2", "zscore_r2"])
r_ag, p_ag = spearmanr(w.pham_r2, w.zscore_r2)
f4D = (ggplot(w.reset_index(), aes("pham_r2", "zscore_r2"))
       + geom_hline(yintercept=0, color="#D9D9D9", size=0.4)
       + geom_vline(xintercept=0, color="#D9D9D9", size=0.4)
       + geom_abline(slope=1, intercept=0, color="black", size=0.5)
       + geom_point(size=2.3, stroke=0.3, color="black", fill="#5B8FC9")
       + annotate("text", x=w.pham_r2.min(), y=w.zscore_r2.max(),
                  label=f"Spearman r = {r_ag:.2f}", size=8, family=FONT, ha="left")
       + labs(x="ρ, published thresholds", y="ρ, z-score ring 2",
              title="Variants agree per section", tag="D") + base())

assemble([(2.55, [(render(f4A, 2.60, 2.55, "4A"), 2.60), (render(f4B, 4.32, 2.55, "4B"), 4.32)]),
          (2.50, [(render(f4C, 3.45, 2.50, "4C"), 3.45), (render(f4D, 3.47, 2.50, "4D"), 3.47)])],
         "Figure4")

# ========== FIGURE 5 ==========
A = asym.copy()
A["Site"] = A.tissue_site.map({"CNS": "CNS", "nonCNS": "Non-CNS"})
A["Panel"] = "Tissue site"
u = mannwhitneyu(A[A.Site == "Non-CNS"].z_difference, A[A.Site == "CNS"].z_difference)
amed = A.groupby("Site", observed=True)["z_difference"].median().reset_index()
top = A.z_difference.max()
f5A = (ggplot(A, aes("Site", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_jitter(aes(fill="Site"), width=0.16, height=0, size=2.2, stroke=0.3,
                     color="black", random_state=0)
       + geom_crossbar(amed, aes(y="z_difference", ymin="z_difference", ymax="z_difference"),
                       width=0.5, color="black", size=0.6)
       + scale_fill_manual(values={"CNS": "#E8A33D", "Non-CNS": "#5B8FC9"}, guide=None)
       + annotate("segment", x=1, xend=2, y=top*1.10, yend=top*1.10, color="black", size=0.6)
       + annotate("text", x=1.5, y=top*1.20, label=f"p = {u.pvalue:.3f}", size=8, family=FONT)
       + scale_y_continuous(expand=(0.05, 0, 0.20, 0)) + facet_wrap("~Panel")
       + labs(x="", y="z difference (myeloid − state)", title="", tag="A")
       + base() + theme(panel_grid_major_x=element_blank()))

cmed = A.groupby("cohort", observed=True)["z_difference"].median().reset_index()
f5B = (ggplot(A, aes("cohort", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_jitter(aes(fill="cohort"), width=0.16, height=0, size=2.0, stroke=0.3,
                     color="black", random_state=0)
       + geom_crossbar(cmed, aes(y="z_difference", ymin="z_difference", ymax="z_difference"),
                       width=0.5, color="black", size=0.6)
       + scale_fill_hue(guide=None)
       + labs(x="", y="z difference", title="Consistent across studies", tag="B")
       + base() + theme(axis_text_x=element_text(rotation=45, ha="right"),
                        panel_grid_major_x=element_blank()))

r_sz, p_sz = spearmanr(A.n_tumour_spots, A.z_difference)
f5C = (ggplot(A, aes("n_tumour_spots", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(size=2.3, stroke=0.3, color="black", fill="#5B8FC9")
       + annotate("text", x=A.n_tumour_spots.min(), y=A.z_difference.max(),
                  label=f"Spearman r = {r_sz:.2f}, p = {p_sz:.2f}", size=8, family=FONT, ha="left")
       + labs(x="Tumour spots (n)", y="z difference",
              title="Not driven by section size", tag="C") + base())

rep = A[A.patient_id.isin(A.patient_id[A.patient_id.duplicated()].unique())].copy()
rep["Panel"] = "Replicate sections"
f5D = (ggplot(rep, aes("patient_id", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_line(aes(group="patient_id"), color="#BDBDBD", size=0.5)
       + geom_point(aes(fill="patient_id"), size=2.8, stroke=0.3, color="black")
       + scale_fill_hue(guide=None) + facet_wrap("~Panel")
       + labs(x="", y="z difference", title="", tag="D")
       + base() + theme(panel_grid_major_x=element_blank()))

assemble([(2.55, [(render(f5A, 2.30, 2.55, "5A"), 2.30), (render(f5B, 2.30, 2.55, "5B"), 2.30),
                  (render(f5C, 2.37, 2.55, "5C"), 2.37)]),
          (2.45, [(render(f5D, 2.60, 2.45, "5D"), 2.60),
                  (render(f4A, 4.32, 2.45, "5pad"), 4.32)])], "Figure5_draft")
print("\nCNS median z_diff:", round(A[A.Site=="CNS"].z_difference.median(),2),
      "| Non-CNS:", round(A[A.Site=="Non-CNS"].z_difference.median(),2),
      "| MWU p =", round(u.pvalue,4))
print("size vs z_diff: r =", round(r_sz,3), "p =", round(p_sz,3))
print("variant agreement r =", round(r_ag,3))
print("replicate patients:", rep.patient_id.unique())
