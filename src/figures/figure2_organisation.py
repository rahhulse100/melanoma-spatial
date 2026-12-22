import os, glob, tarfile, numpy as np, pandas as pd
from scipy.stats import wilcoxon
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
DPI = 300; W = 180/25.4; G = 0.05; FONT = "Liberation Sans"
os.makedirs(".panels", exist_ok=True)

t = glob.glob("/mnt/user-data/uploads/**/tables_v2.tgz", recursive=True)[0]
tarfile.open(t).extractall("tab2")
grid = pd.read_csv("tab2/results2/grid_table.csv")
asym = pd.read_csv("tab2/results3/asym_table.csv")
D    = pd.read_csv("depth_table.csv")
print("grid:", len(grid), "| asym:", len(asym), "| depth:", len(D))
print("asym cols:", list(asym.columns))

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
    f = f".panels/{name}.png"
    (p + theme(figure_size=(w, h), dpi=DPI)).save(f, verbose=False)
    return Image.open(f).convert("RGB")

def assemble(rows, stem):
    Hin = sum(h for h, _ in rows) + G*(len(rows)-1)
    cv = Image.new("RGB", (round(W*DPI), round(Hin*DPI)), "white")
    y = 0.0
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
    print(stem, cv.size, round(cv.width/W, 1), "px/in", f"{Hin*25.4:.0f} mm tall")

def sigfmt(p):
    e = int(np.floor(np.log10(p))); m = p/10**e
    return f"p = {m:.2f}×10$^{{{e}}}$"

# --- A/B: paired Moran's I, raw and depth-residualised
def paired(df, cs, cm, title, tag, strip):
    L = df.melt(id_vars="section_id", value_vars=[cs, cm],
                var_name="Signature", value_name="I")
    L["Signature"] = pd.Categorical(L.Signature.map({cs: "State", cm: "Myeloid"}),
                                    ["State", "Myeloid"])
    L["Panel"] = strip
    p = wilcoxon(df[cm], df[cs]).pvalue
    n = int((df[cm] > df[cs]).sum())
    top = L.I.max()
    return (ggplot(L, aes("Signature", "I"))
            + geom_line(aes(group="section_id"), color="#BDBDBD", size=0.35)
            + geom_point(aes(fill="Signature"), size=2.2, stroke=0.3, color="black")
            + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"}, guide=None)
            + annotate("segment", x=1, xend=2, y=top*1.10, yend=top*1.10, color="black", size=0.6)
            + annotate("text", x=1.5, y=top*1.19, label=sigfmt(p), size=8, family=FONT)
            + annotate("text", x=1.5, y=top*1.31, label=f"{n}/{len(df)} sections", size=8, family=FONT)
            + scale_y_continuous(expand=(0.05, 0, 0.22, 0)) + facet_wrap("~Panel")
            + labs(x="", y="Moran's $I$", title=title, tag=tag) + base()
            + theme(panel_grid_major_x=element_blank()))

pA = paired(D, "I_state", "I_myeloid", "", "A", "Raw")
pB = paired(D, "I_state_depthres", "I_myeloid_depthres", "", "B", "Depth-residualised")

# --- C: matched-null z scores
zc = [c for c in ("z_state", "z_myeloid", "z_difference") if c in asym.columns]
Z = asym.melt(id_vars="section_id", value_vars=zc, var_name="Score", value_name="z")
Z["Score"] = pd.Categorical(Z.Score.map({"z_state": "State", "z_myeloid": "Myeloid",
                                         "z_difference": "Difference"}),
                            ["State", "Myeloid", "Difference"])
Z["Panel"] = "Expression-matched null"
zmed = Z.groupby("Score", observed=True)["z"].median().reset_index()
pC = (ggplot(Z, aes("Score", "z"))
      + geom_hline(yintercept=0, color="black", size=0.5)
      + geom_jitter(aes(fill="Score"), width=0.17, height=0, size=1.9, stroke=0.25,
                    color="black", random_state=0)
      + geom_crossbar(zmed, aes(y="z", ymin="z", ymax="z"), width=0.55, color="black", size=0.6)
      + scale_fill_hue(guide=None) + facet_wrap("~Panel")
      + labs(x="", y="z vs matched null", title="", tag="C") + base()
      + theme(panel_grid_major_x=element_blank()))

# --- D: depth correlations have opposite signs
R = D.melt(id_vars="section_id", value_vars=["r_state_depth", "r_myeloid_depth"],
           var_name="Signature", value_name="r")
R["Signature"] = pd.Categorical(R.Signature.map({"r_state_depth": "State",
                                                 "r_myeloid_depth": "Myeloid"}),
                                ["State", "Myeloid"])
R["Panel"] = "Correlation with depth"
rmed = R.groupby("Signature", observed=True)["r"].median().reset_index()
pD = (ggplot(R, aes("Signature", "r"))
      + geom_hline(yintercept=0, color="black", size=0.5)
      + geom_jitter(aes(fill="Signature"), width=0.17, height=0, size=1.9, stroke=0.25,
                    color="black", random_state=0)
      + geom_crossbar(rmed, aes(y="r", ymin="r", ymax="r"), width=0.55, color="black", size=0.6)
      + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"}, guide=None)
      + facet_wrap("~Panel")
      + labs(x="", y="Spearman r with log counts", title="", tag="D") + base()
      + theme(panel_grid_major_x=element_blank()))

# --- E: shrinkage, raw -> residualised, per section
S = pd.concat([
    pd.DataFrame({"section_id": D.section_id, "Signature": "State",
                  "raw": D.I_state, "res": D.I_state_depthres}),
    pd.DataFrame({"section_id": D.section_id, "Signature": "Myeloid",
                  "raw": D.I_myeloid, "res": D.I_myeloid_depthres})])
S["Signature"] = pd.Categorical(S.Signature, ["State", "Myeloid"])
pE = (ggplot(S, aes("raw", "res", fill="Signature"))
      + geom_abline(slope=1, intercept=0, color="black", size=0.5)
      + geom_point(size=2.2, stroke=0.3, color="black")
      + scale_fill_manual(values={"State": "#5B8FC9", "Myeloid": "#C0392B"})
      + labs(x="Moran's $I$ raw", y="Moran's $I$ depth-residualised",
             title="Depth removes magnitude, not order", tag="E") + base()
      + theme(legend_position="right", legend_direction="vertical", legend_title=element_blank()))

r1, r2 = 2.60, 2.55
assemble([(r1, [(render(pA, 1.95, r1, "2A"), 1.95),
                (render(pB, 2.25, r1, "2B"), 2.25),
                (render(pC, 2.72, r1, "2C"), 2.72)]),
          (r2, [(render(pD, 2.60, r2, "2D"), 2.60),
                (render(pE, 4.32, r2, "2E"), 4.32)])], "Figure2")
