
"""Figures 6 and 7 in the same house style as Figures 1-5.

Figure 6 asks whether the organization asymmetry is driven by tissue site,
contributing study, section size or patient, under the corrected GSE250636
donor mapping. Figure 7 gives the cellular attribution of VCAN and THBS1 in
two independent single-cell references.

    python3 src/figures/figure6_and_7.py [OUT_DIR] [DEST_DIR]
"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

R    = sys.argv[1] if len(sys.argv) > 1 else "."
DEST = sys.argv[2] if len(sys.argv) > 2 else "."
DPI = 300; W = 180 / 25.4; G = 0.05; FONT = "Liberation Sans"
PANELS = os.path.join(DEST, ".panels"); os.makedirs(PANELS, exist_ok=True)


def base():
    """Identical to the theme used by Figures 1-5."""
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
    height_in = sum(h for h, _ in rows) + G * (len(rows) - 1)
    cv = Image.new("RGB", (round(W * DPI), round(height_in * DPI)), "white")
    y = 0.0
    for h, items in rows:
        row_w = sum(it[1] for it in items) + G * (len(items) - 1)
        x = max(0.0, (W - row_w) / 2.0)
        for item in items:
            img, w = item[0], item[1]
            hi = item[2] if len(item) > 2 else h          # per-item height, top-aligned
            cv.paste(img.resize((round(w * DPI), round(hi * DPI)), Image.LANCZOS),
                     (round(x * DPI), round(y * DPI)))
            x += w + G
        y += h + G
    cv.save(os.path.join(DEST, stem + ".tif"), compression="tiff_lzw", dpi=(DPI, DPI))
    cv.save(os.path.join(DEST, stem + ".png"), dpi=(DPI, DPI))
    print(stem, cv.size, "%.0f mm tall" % (height_in * 25.4))


def jitter(labels, order, width, seed):
    pos = np.array([order.index(v) + 1.0 for v in labels])
    return pos + np.random.default_rng(seed).uniform(-width, width, len(pos))


# ===================== FIGURE 6: stratification =====================
# GEO's design field for GSE250636 states five LMD samples and four extracranial
# metastases from two patients; the pipeline had parsed nine sample titles as
# nine donors. Correct that before any donor-level grouping.
AB = {"GSM7983359": "LMD A", "GSM7983360": "LMD A", "GSM7983366": "LMD A",
      "GSM7983358": "LMD B", "GSM7983361": "LMD B", "GSM7983362": "LMD B",
      "GSM7983363": "LMD B", "GSM7983364": "LMD B", "GSM7983365": "LMD B"}

# GSE316760 deposits mel2 and mel3 with no donor annotation and no publication;
# they are counted as one patient throughout (see Methods), so they group as one
# donor here and appear among the replicate donors in panel D.
POOL = {"GSM9459774": "mel2/3", "GSM9459775": "mel2/3"}

A = pd.read_csv(os.path.join(R, "asym", "asym_table.csv"))
A["donor"] = A.patient_id.map({**AB, **POOL}).fillna(A.patient_id)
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
       + labs(x="", y="z difference (myeloid \u2212 state)", title="By tissue site", tag="A")
       + base() + theme(panel_grid_major_x=element_blank()))

CORD = sorted(A.cohort.unique())
CLAB = [c.replace("GSE", "") for c in CORD]
A["x_coh"] = jitter(A.cohort, CORD, 0.16, 20260105)
cmed = A.groupby("cohort", observed=True)["z_difference"].median().reset_index()
cmed["x_coh"] = [CORD.index(v) + 1.0 for v in cmed.cohort]
f6B = (ggplot(A, aes("x_coh", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(aes(fill="cohort"), size=2.0, stroke=0.3, color="black")
       + geom_crossbar(cmed, aes(x="x_coh", y="z_difference", ymin="z_difference",
                                 ymax="z_difference"), width=0.5, color="black", size=0.6)
       + scale_fill_manual(values={"GSE250636": "#4C72B0", "GSE271422": "#DD8452",
                                   "GSE316760": "#55A868", "GSE320041": "#C44E52"}, guide=None)
       + scale_x_continuous(breaks=list(range(1, len(CORD) + 1)), labels=CLAB,
                            limits=(0.5, len(CORD) + 0.5))
       + labs(x="", y="z difference", title="By contributing study", tag="B")
       + base() + theme(panel_grid_major_x=element_blank()))

r_sz, p_sz = spearmanr(A.n_tumour_spots, A.z_difference)
f6C = (ggplot(A, aes("n_tumour_spots", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(size=2.3, stroke=0.3, color="black", fill="#5B8FC9")
       + annotate("text", x=A.n_tumour_spots.min(), y=A.z_difference.max(),
                  label="Spearman $\\rho$ = %.2f, p = %.2f" % (r_sz, p_sz),
                  size=8, family=FONT, ha="left")
       + labs(x="Tumor spots (n)", y="z difference",
              title="Against section size", tag="C") + base())

# Four donors are confirmed repeats from series metadata. The GSE316760 pair is
# pooled on an unresolved linkage, so it is drawn open and ordered last: agreement
# between mel2 and mel3 is not evidence of within-person concordance.
UNCERTAIN = "mel2/3"
rep = A[A.donor.isin(A.donor[A.donor.duplicated()].unique())].copy()
rep["confirmed"] = rep.donor != UNCERTAIN
_conf = [d for d in rep[rep.confirmed].groupby("donor").size()
         .sort_values(ascending=False).index]
RORD = _conf + ([UNCERTAIN] if (~rep.confirmed).any() else [])
RLAB = ["%s\n(%d)%s" % (d, (rep.donor == d).sum(),
                        "" if d != UNCERTAIN else "\nunresolved") for d in RORD]
rep["x_rep"] = jitter(rep.donor, RORD, 0.14, 20260106)
rmed = rep.groupby("donor", observed=True)["z_difference"].median().reset_index()
rmed["x_rep"] = [RORD.index(v) + 1.0 for v in rmed.donor]
rmed["confirmed"] = rmed.donor != UNCERTAIN
f6D = (ggplot(rep, aes("x_rep", "z_difference"))
       + geom_hline(yintercept=0, color="black", size=0.5)
       + geom_point(rep[rep.confirmed], aes(fill="donor"),
                    size=2.4, stroke=0.3, color="black")
       + geom_point(rep[~rep.confirmed], size=2.4, stroke=0.6,
                    color="black", fill="white")
       + geom_crossbar(rmed[rmed.confirmed],
                       aes(x="x_rep", y="z_difference", ymin="z_difference",
                           ymax="z_difference"), width=0.5, color="black", size=0.6)
       + geom_crossbar(rmed[~rmed.confirmed],
                       aes(x="x_rep", y="z_difference", ymin="z_difference",
                           ymax="z_difference"), width=0.5, color="black", size=0.6,
                       linetype="dashed")
       + scale_fill_hue(guide=None)
       + scale_x_continuous(breaks=list(range(1, len(RORD) + 1)), labels=RLAB,
                            limits=(0.5, len(RORD) + 0.5))
       + labs(x="", y="z difference", title="Repeated sections", tag="D")
       + base() + theme(panel_grid_major_x=element_blank()))

# Shows: Stratification of the organization asymmetry: four panels of z difference
# (myeloid minus state) per section, by tissue site, study, section size and donor.
# Non-CNS median 3.90 vs CNS 0.55 (Mann-Whitney p = 0.011); size Spearman 0.11, p = 0.55.
# Panel D: four confirmed repeated donors filled, the unresolved GSE316760 pair open.
# Methods:
# 1. Per-section z difference read from the matched gene-set null table, 29 sections.
# 2. GSE250636 donors corrected to the two patients GEO's design field states.
# 3. Points jittered horizontally from a fixed seed; black bar is the group median.
# 4. Tissue site compared by Mann-Whitney; section size by Spearman correlation.
# 5. Panel D keeps only donors contributing more than one section; n per donor in the label.
assemble([(2.55, [(render(f6A, 2.30, 2.55, "f6a"), 2.30),
                  (render(f6B, 2.30, 2.55, "f6b"), 2.30),
                  (render(f6C, 2.37, 2.55, "f6c"), 2.37)]),
          (2.50, [(render(f6D, 3.20, 2.50, "f6d"), 3.20)])], "Figure6")

# ===================== FIGURE 7: cellular attribution =====================
CLS = ["CAF", "Macrophage", "Endothelial", "Malignant"]
old = pd.read_csv(os.path.join(R, "attrib", "lineage_by_donor.csv"))
new = pd.read_csv(os.path.join(R, "attrib", "new_cohort_lineage.csv"))
new["cls"] = new.cls.map({"CAF": "CAF", "Macrophage": "Macrophage",
                          "Endo.": "Endothelial", "Mal": "Malignant"})
nd_old = old.donor.nunique()
nd_new = new.donor.nunique()
REF = {"old": "Tirosh, %d donors" % nd_old, "new": "Independent, %d donors" % nd_new}

# Donors are the independent unit, and several classes rest on fewer than ten of
# them, so every bar carries a donor bootstrap interval. Without it the apparent
# ordering of classes cannot be told from sampling noise.
rng = np.random.default_rng(20261224)

def donor_ci(v, B=20000):
    v = np.asarray(v, dtype=float); v = v[np.isfinite(v)]
    if len(v) == 0: return np.nan, np.nan, np.nan, 0
    bs = rng.choice(v, (B, len(v)), replace=True).mean(1)
    return v.mean(), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), len(v)

rows = []
for g in ["VCAN", "THBS1"]:
    for c in CLS:
        for key, df, col in [("old", old, "det_frac"), ("new", new, "det")]:
            m, lo, hi, nd = donor_ci(df[(df.gene == g) & (df.cls == c)][col])
            rows.append({"gene": g, "cls": c, "ref": REF[key],
                         "frac": m, "lo": lo, "hi": hi, "n_donors": nd})
D = pd.DataFrame(rows)
D["cls"] = pd.Categorical(D.cls, CLS[::-1])
D["ref"] = pd.Categorical(D.ref, [REF["old"], REF["new"]])
print(D[["gene","cls","ref","frac","lo","hi","n_donors"]].round(3).to_string(index=False))


def bar(g, tag, key):
    """One key serves the figure: it sits in panel A's empty upper right."""
    t = (theme(panel_grid_major_y=element_blank(), legend_title=element_blank(),
               legend_position="bottom", legend_direction="horizontal")
         if key else theme(panel_grid_major_y=element_blank(), legend_position="none"))
    return (ggplot(D[D.gene == g], aes("cls", "frac", fill="ref"))
            + geom_col(position=position_dodge(width=0.75), width=0.7,
                       color="black", size=0.4)
            + geom_errorbar(aes(ymin="lo", ymax="hi"),
                            position=position_dodge(width=0.75), width=0.28, size=0.4)
            + scale_fill_manual(values={REF["old"]: "#4C72B0", REF["new"]: "#DD8452"})
            + scale_y_continuous(limits=(0, 1.02), expand=(0, 0, 0.02, 0))
            + coord_flip()
            + labs(x="", y="Fraction of cells detecting", title=g, tag=tag)
            + base() + t)


# Shows: Cellular attribution of VCAN and THBS1: grouped bars of the fraction of cells
# detecting each gene in four cell classes, in two independent single-cell references.
# VCAN CAF 0.82 vs macrophage 0.59 in the first reference, 0.32 vs 0.47 in the second;
# malignant cells lowest for both genes in both (0.18, 0.10 and 0.16, 0.11).
# Methods:
# 1. Detection fraction per donor and cell class taken from each reference's own table.
# 2. Averaged across every donor contributing cells of that class, donors weighted equally.
# 3. The second reference is restricted to the component sharing no cell identifier with the first.
# 4. Cell classes are the references' own labels; no reclassification was applied.
# 5. Bars are plain detection fractions, not model estimates, so they carry no interval.
assemble([(2.78, [(render(bar("VCAN", "A", True), 3.45, 2.78, "f7a"), 3.45, 2.78),
                  (render(bar("THBS1", "B", False), 3.45, 2.45, "f7b"), 3.45, 2.45)])], "Figure7")

print("\nCNS median z:", round(A[A.Site == "CNS"].z_difference.median(), 2),
      "| Non-CNS:", round(A[A.Site == "Non-CNS"].z_difference.median(), 2),
      "| MWU p =", round(u.pvalue, 4))
print("size vs z: rho =", round(r_sz, 3), "p =", round(p_sz, 3))
print("donors:", A.donor.nunique(), "| replicate donors:", dict(zip(RORD, [int((rep.donor == d).sum()) for d in RORD])))
print("reference donor counts: old", nd_old, "new", nd_new)
