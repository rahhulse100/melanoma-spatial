"""Figure 3: calibration, information loss and power of the two null models.

Panels A-C and E show that naive permutation is miscalibrated under spatial
autocorrelation while the torus shift is not; D, F and G show that the
calibrated test retains power and that the closed-form n_eff matches the
simulated one. Reads the outputs of src/simulate.py.

    python3 src/figures/figure3_simulation.py [OUT_DIR] [DEST_DIR]
"""
import os, sys, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

OUT  = sys.argv[1] if len(sys.argv) > 1 else "out"
DEST = sys.argv[2] if len(sys.argv) > 2 else "."
DPI = 300; W = 180 / 25.4; G = 0.05; FONT = "Liberation Sans"
PANELS = os.path.join(DEST, ".panels")
os.makedirs(PANELS, exist_ok=True)

SIM = os.path.join(OUT, "simulation")
S  = pd.read_csv(os.path.join(SIM, "null_simulation.csv"))
P7 = pd.read_csv(os.path.join(SIM, "fig7_simulation.csv"))

# Same hex offsets and weighting as src/simulate.py, so the Moran's I printed
# on panel B is on the same scale as the simulation's own morans_I column.
HEX = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]


def morans(f):
    d = f - f.mean()
    num = sum(float(np.sum(d * np.roll(np.roll(d, dr, 0), dc, 1))) for dr, dc in HEX)
    return (f.size / (len(HEX) * f.size)) * (num / float(np.sum(d * d)))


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
    """Paste rendered panels onto one canvas, each row centered on the page width."""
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


FILL = scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0, name="z")
IMG  = theme(axis_text=element_blank(), axis_ticks_major=element_blank(),
             panel_grid=element_blank(), legend_position="right")

rng = np.random.default_rng(3); R = C = 60


def field(sigma):
    f = gaussian_filter(rng.standard_normal((R, C)), sigma=sigma, mode="wrap")
    return (f - f.mean()) / f.std()


def tidy(mat, lab, key):
    return pd.DataFrame({"r": np.repeat(np.arange(R), C), "c": np.tile(np.arange(C), R),
                         "v": mat.ravel(), key: lab})


A1, A2 = field(1.5), field(1.5)
df = pd.concat([tidy(A1, "Field A (state)", "Field"), tidy(A2, "Field B (myeloid)", "Field")])
pA = (ggplot(df, aes("c", "r", fill="v")) + geom_tile() + FILL
      + facet_wrap("~Field") + coord_equal()
      + labs(x="", y="", title="Independent fields, each spatially smooth", tag="A")
      + base() + IMG)

rng2 = np.random.default_rng(11)
F = field(1.5)
perm = rng2.permutation(F.ravel()).reshape(F.shape)
shift = np.roll(np.roll(F, 23, 0), 17, 1)
NUL = pd.concat([tidy(F,     "Observed field (I = %.2f)"     % morans(F),     "Panel"),
                 tidy(perm,  "Naive permutation (I = %.2f)"  % morans(perm),  "Panel"),
                 tidy(shift, "Torus shift (I = %.2f)"        % morans(shift), "Panel")])
NUL["Panel"] = pd.Categorical(NUL.Panel, NUL.Panel.unique())
pB = (ggplot(NUL, aes("c", "r", fill="v")) + geom_tile() + FILL
      + facet_wrap("~Panel") + coord_equal()
      + labs(x="", y="", title="What each null model does to the spatial structure", tag="B")
      + base() + IMG)

g = S.groupby("sigma").apply(lambda d: pd.Series({
        "morans_I": d.morans_I.median(),
        "Naive permutation": (d.p_naive < 0.05).mean() * 100,
        "Torus shift": (d.p_torus < 0.05).mean() * 100,
        "n_eff": 1 + 1 / (d.sd_torus.median() ** 2)}), include_groups=False).reset_index()
L = g.melt(id_vars=["sigma", "morans_I", "n_eff"],
           value_vars=["Naive permutation", "Torus shift"],
           var_name="Null model", value_name="fpr")
pC = (ggplot(L, aes("morans_I", "fpr", color="Null model", shape="Null model"))
      + geom_hline(yintercept=5, linetype="dashed", color="black", size=0.7)
      + geom_line(size=1.0) + geom_point(size=3.0, stroke=0.5)
      + scale_color_manual(values={"Naive permutation": "#C0392B", "Torus shift": "#5B8FC9"})
      + scale_shape_manual(values=["o", "^"]) + scale_y_continuous(limits=(0, 100))
      + annotate("text", x=0.52, y=9.5, label="nominal 5%", size=8, family=FONT)
      + labs(x="Moran's $I$ of the simulated fields", y="False positive rate (%)",
             title="Naive testing is miscalibrated", tag="C")
      + base() + theme(legend_position=(0.70, 0.45), legend_title=element_blank()))

q = (P7.groupby(["sigma", "alpha"]).apply(lambda d: pd.Series({
        "morans_I": d.I.median(), "power": (d.p < 0.05).mean() * 100,
        "median_rho": d.rho.median()}), include_groups=False).reset_index())
LAB = {0.75: "Moran's I \u2248 0.32", 1.5: "Moran's I \u2248 0.74", 2.5: "Moran's I \u2248 0.90"}
q["Autocorrelation"] = pd.Categorical(q.sigma.map(LAB), list(LAB.values()))
COL = {"Moran's I \u2248 0.32": "#5B8FC9", "Moran's I \u2248 0.74": "#E8A33D",
       "Moran's I \u2248 0.90": "#C0392B"}
pD = (ggplot(q, aes("alpha", "power", color="Autocorrelation", shape="Autocorrelation"))
      + geom_hline(yintercept=80, linetype="dashed", color="black", size=0.7)
      + geom_hline(yintercept=5, linetype="dotted", color="black", size=0.6)
      + geom_line(size=1.0) + geom_point(size=3.0, stroke=0.5)
      + scale_color_manual(values=COL) + scale_shape_manual(values=["o", "s", "^"])
      + scale_y_continuous(limits=(0, 100))
      + annotate("text", x=0.56, y=84.5, label="80% power", size=8, family=FONT)
      + labs(x="True coupling between fields (\u03b1)", y="Detection rate (%)",
             title="The calibrated test retains power", tag="D")
      + base() + theme(legend_position=(0.70, 0.42), legend_title=element_blank()))

pE = (ggplot(g, aes("morans_I", "n_eff"))
      + geom_hline(yintercept=R * C, linetype="dotted", color="black", size=0.7)
      + geom_line(size=1.0, color="#2CA02C")
      + geom_point(size=3.0, stroke=0.5, fill="#2CA02C", color="black")
      + scale_y_log10()
      + annotate("text", x=0.46, y=4600, label="n = %d" % (R * C), size=8, family=FONT)
      + labs(x="Moran's $I$", y="Effective sample size",
             title="Information collapses", tag="E") + base())

nul = P7[P7.alpha == 0.0]
lim = (float(min(nul.n_eff_crh.min(), nul.n_eff_torus.min())) * 0.85,
       float(max(nul.n_eff_crh.max(), nul.n_eff_torus.max())) * 1.15)
rel = (nul.n_eff_crh - nul.n_eff_torus).abs() / nul.n_eff_torus * 100
err, p90 = rel.median(), rel.quantile(0.90)
lr = np.corrcoef(np.log(nul.n_eff_crh), np.log(nul.n_eff_torus))[0, 1]
nul = nul.assign(Autocorrelation=pd.Categorical(nul.sigma.map(LAB), list(LAB.values())))
pF = (ggplot(nul, aes("n_eff_torus", "n_eff_crh", color="Autocorrelation", shape="Autocorrelation"))
      + geom_abline(intercept=0, slope=1, linetype="dashed", color="black", size=0.7)
      + geom_point(size=2.2, alpha=0.75, stroke=0.4)
      + scale_color_manual(values=COL, guide=None)
      + scale_shape_manual(values=["o", "s", "^"], guide=None)
      + scale_x_log10(limits=lim) + scale_y_log10(limits=lim)
      + annotate("text", x=lim[0] * 3.0, y=lim[1] * 0.70, family=FONT, size=7.5,
                 label="median error %.0f%%\nr = %.2f" % (err, lr))
      + labs(x="n_eff, torus variance", y="n_eff, closed form",
             title="Closed form agrees", tag="F") + base())

pG = (ggplot(q[q.alpha > 0], aes("median_rho", "power",
                                 color="Autocorrelation", shape="Autocorrelation"))
      + geom_hline(yintercept=80, linetype="dashed", color="black", size=0.7)
      + geom_line(size=1.0) + geom_point(size=3.0, stroke=0.5)
      + scale_color_manual(values=COL, guide=None)
      + scale_shape_manual(values=["o", "s", "^"], guide=None)
      + scale_y_continuous(limits=(0, 100))
      + labs(x="Observable Spearman \u03c1", y="Detection rate (%)",
             title="Power in observable units", tag="G") + base())

assemble([(1.85, [(render(pA, 4.70, 1.85, "f3a"), 4.70)]),
          (2.05, [(render(pB, 7.00, 2.05, "f3b"), 7.00)]),
          (2.30, [(render(pC, 3.45, 2.30, "f3c"), 3.45),
                  (render(pD, 3.47, 2.30, "f3d"), 3.47)]),
          (2.25, [(render(pE, 2.30, 2.25, "f3e"), 2.30),
                  (render(pF, 2.30, 2.25, "f3f"), 2.30),
                  (render(pG, 2.30, 2.25, "f3g"), 2.30)])], "Figure3")

print(g.round(3).to_string(index=False))
print("\nn_eff agreement: median %.1f%%, p90 %.1f%%, log-corr %.3f, n=%d"
      % (err, p90, lr, len(nul)))
mde = (q[q.power >= 80].groupby("Autocorrelation", observed=True)
       .agg(alpha=("alpha", "min"), morans_I=("morans_I", "median")).reset_index())
print("\nSmallest coupling reaching 80% power:")
print(mde.round(3).to_string(index=False))
