"""Figure 2: the organisation asymmetry, at the first ring and across spatial lag.

Panels A-E compare Moran's I of the tumour state axis against the myeloid
signature per section; F-G repeat the comparison at every ring of the hex
lattice. Reads the concatenated tables written by the cluster jobs.

    python3 src/figures/figure2_organisation.py [OUT_DIR] [DEST_DIR]
"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import wilcoxon
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

OUT  = sys.argv[1] if len(sys.argv) > 1 else "out"
DEST = sys.argv[2] if len(sys.argv) > 2 else "."
DPI = 300; W = 180 / 25.4; G = 0.05; FONT = "Liberation Sans"
PANELS = os.path.join(DEST, ".panels")
os.makedirs(PANELS, exist_ok=True)

D  = pd.read_csv(os.path.join(OUT, "depth", "depth_table.csv"))
D  = D[D.I_state.notna()].reset_index(drop=True)
AS = pd.read_csv(os.path.join(OUT, "asym", "asym_table.csv"))
CG = pd.read_csv(os.path.join(OUT, "correlogram", "correlogram_table.csv"))
CG = CG[CG.morans_I.notna()]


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


def paired(df, a, b, title, tag, ylab, pstr):
    d = pd.concat([pd.DataFrame({"sec": df.section_id, "Signature": "State",   "I": df[a]}),
                   pd.DataFrame({"sec": df.section_id, "Signature": "Myeloid", "I": df[b]})]).dropna()
    d["Signature"] = pd.Categorical(d.Signature, ["State", "Myeloid"])
    n = int((df[b] > df[a]).sum()); tot = int(df[[a, b]].dropna().shape[0]); top = float(d.I.max())
    return (ggplot(d, aes("Signature", "I"))
            + geom_line(aes(group="sec"), color="#B0B0B0", size=0.45, alpha=0.8)
            + geom_point(aes(fill="Signature"), size=2.0, stroke=0.3, color="black")
            + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"}, guide=None)
            + annotate("text", x=1.5, y=top * 1.12, label="%d/%d\n%s" % (n, tot, pstr),
                       size=7.5, family=FONT)
            + scale_y_continuous(expand=(0.05, 0, 0.22, 0))
            + labs(x="", y=ylab, title=title, tag=tag) + base())


# Mathtext, not unicode superscripts: Liberation Sans has no superscript-minus glyph.
pA = paired(D, "I_state", "I_myeloid", "Raw scores", "A", "Moran's $I$",
            r"$p = 1.03 \times 10^{-5}$")
pB = paired(D, "I_state_depthres", "I_myeloid_depthres", "Depth-residualised", "B",
            "Moran's $I$", r"$p = 3.37 \times 10^{-6}$")

Z = pd.concat([pd.DataFrame({"g": "State",      "z": AS.z_state}),
               pd.DataFrame({"g": "Myeloid",    "z": AS.z_myeloid}),
               pd.DataFrame({"g": "Difference", "z": AS.z_difference})]).dropna()
Z["g"] = pd.Categorical(Z.g, ["State", "Myeloid", "Difference"])
ZORD = ["State", "Myeloid", "Difference"]
Z["x"] = jitter(Z.g, ZORD, 0.16, 20260101)
zmed = Z.groupby("g", observed=True).z.median().reset_index()
zmed["x"] = [ZORD.index(v) + 1.0 for v in zmed.g]
pC = (ggplot(Z, aes("x", "z")) + geom_hline(yintercept=0, color="black", size=0.5)
      + geom_point(aes(fill="g"), size=1.8, stroke=0.25, color="black")
      + geom_crossbar(zmed, aes(x="x", y="z", ymin="z", ymax="z"), width=0.5,
                      color="black", size=0.6)
      + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B",
                                  "Difference": "#2CA02C"}, guide=None)
      + scale_x_continuous(breaks=[1, 2, 3], labels=ZORD, limits=(0.5, 3.5))
      + labs(x="", y="z vs matched null", title="Both exceed matched nulls", tag="C") + base())

R = D.melt(id_vars="section_id", value_vars=["r_state_depth", "r_myeloid_depth"],
           var_name="g", value_name="r")
R["g"] = pd.Categorical(R.g.map({"r_state_depth": "State", "r_myeloid_depth": "Myeloid"}),
                        ["State", "Myeloid"])
RORD = ["State", "Myeloid"]
R = R.dropna(subset=["r"])
R["x"] = jitter(R.g, RORD, 0.16, 20260102)
rmed = R.groupby("g", observed=True).r.median().reset_index()
rmed["x"] = [RORD.index(v) + 1.0 for v in rmed.g]
pD = (ggplot(R, aes("x", "r")) + geom_hline(yintercept=0, color="black", size=0.5)
      + geom_point(aes(fill="g"), size=1.8, stroke=0.25, color="black")
      + geom_crossbar(rmed, aes(x="x", y="r", ymin="r", ymax="r"), width=0.5,
                      color="black", size=0.6)
      + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"}, guide=None)
      + scale_x_continuous(breaks=[1, 2], labels=RORD, limits=(0.5, 2.5))
      + labs(x="", y="Spearman r with log counts", title="Opposite signs with depth", tag="D")
      + base())

E = pd.concat([pd.DataFrame({"raw": D.I_state,   "res": D.I_state_depthres,   "Signature": "State"}),
               pd.DataFrame({"raw": D.I_myeloid, "res": D.I_myeloid_depthres, "Signature": "Myeloid"})]).dropna()
E["Signature"] = pd.Categorical(E.Signature, ["State", "Myeloid"])
pE = (ggplot(E, aes("raw", "res", fill="Signature"))
      + geom_abline(slope=1, intercept=0, color="black", size=0.5)
      + geom_point(size=2.0, stroke=0.3, color="black")
      + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"})
      + labs(x="Moran's $I$ raw", y="Moran's $I$ residualised",
             title="Magnitude removed, order kept", tag="E")
      + base() + theme(legend_position=(0.80, 0.17), legend_title=element_blank()))

NAMES = {"stroma_all": "Stroma", "myeloid_all": "Myeloid (all)",
         "myeloid_tumour": "Myeloid (tumour)", "state": "Tumour state",
         "lineage_tumour": "Lineage", "kera_all": "Keratinocyte"}
COLS = {"Stroma": "#8172B3", "Myeloid (all)": "#5B8FC9", "Myeloid (tumour)": "#2CA02C",
        "Tumour state": "#C0392B", "Lineage": "#DD8452", "Keratinocyte": "#9E9E9E"}
med = (CG[CG.field.isin(NAMES)].assign(Compartment=lambda d: d.field.map(NAMES))
       .groupby(["Compartment", "ring"], observed=True).morans_I.median().reset_index())
med["Compartment"] = pd.Categorical(med.Compartment, list(COLS))
pF = (ggplot(med, aes("ring", "morans_I", color="Compartment", shape="Compartment"))
      + geom_line(size=0.9) + geom_point(size=2.2, stroke=0.4)
      + scale_color_manual(values=COLS)
      + scale_x_continuous(breaks=sorted(CG.ring.unique()))
      + labs(x="Ring (lag)", y="Median Moran's $I$",
             title="Ordering stable across scale", tag="F")
      + base() + theme(legend_position=(0.70, 0.68), legend_title=element_blank(),
                       legend_text=element_text(size=7)))

rows = []
for r in sorted(CG.ring.unique()):
    w = CG[CG.ring == r].pivot_table(index="section_id", columns="field", values="morans_I")
    a, b = w.myeloid_tumour.values, w.state.values
    ok = ~(np.isnan(a) | np.isnan(b)); a, b = a[ok], b[ok]
    rows.append((r, int((a > b).sum()), len(a), wilcoxon(a, b).pvalue))
S = pd.DataFrame(rows, columns=["ring", "n", "tot", "p"])
S["lab"] = np.where(S.p < 0.05, "*", "")
pG = (ggplot(S, aes("ring", "n"))
      + geom_col(fill="#2CA02C", color="black", size=0.4, width=0.68)
      + geom_hline(yintercept=S.tot.iloc[0] / 2, linetype="dotted", color="black", size=0.6)
      + geom_text(aes(label="lab"), nudge_y=0.9, size=10, family=FONT)
      + scale_x_continuous(breaks=S.ring.tolist())
      + scale_y_continuous(limits=(0, S.tot.iloc[0] + 3), expand=(0, 0, 0.02, 0))
      + labs(x="Ring (lag)", y="Sections, myeloid > state (of %d)" % S.tot.iloc[0],
             title="Holds at every lag", tag="G") + base())

assemble([(2.25, [(render(pA, 2.25, 2.25, "f2a"), 2.25),
                  (render(pB, 2.25, 2.25, "f2b"), 2.25),
                  (render(pC, 2.40, 2.25, "f2c"), 2.40)]),
          (2.25, [(render(pD, 2.30, 2.25, "f2d"), 2.30),
                  (render(pE, 2.60, 2.25, "f2e"), 2.60)]),
          (2.35, [(render(pF, 3.30, 2.35, "f2f"), 3.30),
                  (render(pG, 3.30, 2.35, "f2g"), 3.30)])], "Figure2")
print(S.to_string(index=False))
