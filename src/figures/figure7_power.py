import os, numpy as np, pandas as pd
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
DPI=300; W=180/25.4; G=0.05; FONT="Liberation Sans"
os.makedirs(".panels", exist_ok=True)
P = pd.read_csv("power_simulation.csv")

def base():
    return (theme_bw(base_size=10, base_family=FONT)
            + theme(axis_text=element_text(size=8,color="black"),
                    axis_title=element_text(size=9,color="black"),
                    plot_title=element_text(size=10,face="bold",ha="center"),
                    legend_text=element_text(size=8), legend_title=element_text(size=8),
                    plot_tag=element_text(size=12,face="bold"),
                    legend_key_size=8, legend_background=element_blank(),
                    legend_key=element_blank(), panel_grid_minor=element_blank(),
                    panel_border=element_rect(color="black",size=0.7),
                    strip_background=element_rect(fill="#D9D9D9",color="black",size=0.7),
                    strip_text=element_text(size=9,color="black"), plot_margin=0.004))
def render(p,w,h,n):
    f=f".panels/{n}.png"; (p+theme(figure_size=(w,h),dpi=DPI)).save(f,verbose=False)
    return Image.open(f).convert("RGB")
def assemble(rows, stem):
    Hin=sum(h for h,_ in rows)+G*(len(rows)-1)
    cv=Image.new("RGB",(round(W*DPI),round(Hin*DPI)),"white"); y=0.0
    for h,items in rows:
        x=0.0
        for img,w in items:
            cv.paste(img.resize((round(w*DPI),round(h*DPI)),Image.LANCZOS),(round(x*DPI),round(y*DPI))); x+=w+G
        y+=h+G
    cv.save(f"{stem}.tif",compression="tiff_lzw",dpi=(DPI,DPI)); cv.save(f"{stem}.png",dpi=(DPI,DPI))
    os.makedirs(".cache",exist_ok=True)
    cv.resize((cv.width//3,cv.height//3),Image.LANCZOS).save(f".cache/{stem}.png")
    print(stem, cv.size, round(cv.width/W,1),"px/in", f"{Hin*25.4:.0f} mm")

g = (P.groupby(["sigma","alpha"]).apply(lambda d: pd.Series({
        "morans_I": d.morans_I.median(),
        "power": (d.p<0.05).mean()*100,
        "median_rho": d.rho.median(),
        "n_eff": 1+1/(d.sd_tor.median()**2)}), include_groups=False).reset_index())
g["Autocorrelation"] = pd.Categorical(
    g.sigma.map({0.75:"Moran's I ≈ 0.32", 1.5:"Moran's I ≈ 0.74", 2.5:"Moran's I ≈ 0.90"}),
    ["Moran's I ≈ 0.32","Moran's I ≈ 0.74","Moran's I ≈ 0.90"])
COL = {"Moran's I ≈ 0.32":"#5B8FC9", "Moran's I ≈ 0.74":"#E8A33D", "Moran's I ≈ 0.90":"#C0392B"}

pA=(ggplot(g, aes("alpha","power",color="Autocorrelation",shape="Autocorrelation"))
    + geom_hline(yintercept=80, linetype="dashed", color="black", size=0.7)
    + geom_hline(yintercept=5, linetype="dotted", color="black", size=0.6)
    + geom_line(size=1.0) + geom_point(size=3.0, stroke=0.5)
    + scale_color_manual(values=COL) + scale_shape_manual(values=["o","s","^"])
    + scale_y_continuous(limits=(0,100))
    + annotate("text", x=0.56, y=84.5, label="80% power", size=8, family=FONT)
    + labs(x="True coupling between fields (α)", y="Detection rate (%)",
           title="The calibrated test retains power", tag="A")
    + base() + theme(legend_position=(0.70,0.42), legend_title=element_blank()))

pB=(ggplot(g[g.alpha>0], aes("median_rho","power",color="Autocorrelation",shape="Autocorrelation"))
    + geom_hline(yintercept=80, linetype="dashed", color="black", size=0.7)
    + geom_line(size=1.0) + geom_point(size=3.0, stroke=0.5)
    + scale_color_manual(values=COL, guide=None) + scale_shape_manual(values=["o","s","^"], guide=None)
    + scale_y_continuous(limits=(0,100))
    + labs(x="Observable Spearman ρ", y="Detection rate (%)",
           title="Power against the quantity actually reported", tag="B")
    + base())

mde = (g[g.power>=80].groupby("Autocorrelation", observed=True)
         .agg(alpha=("alpha","min"), morans_I=("morans_I","median"),
              n_eff=("n_eff","median")).reset_index())
pC=(ggplot(mde, aes("morans_I","alpha"))
    + geom_line(size=1.0, color="#2CA02C")
    + geom_point(size=4.0, stroke=0.5, fill="#2CA02C", color="black")
    + geom_text(aes(label="alpha"), nudge_y=0.022, size=8, family=FONT, format_string="α = {:.1f}")
    + scale_y_continuous(limits=(0.1,0.42))
    + labs(x="Moran's I of the fields", y="Smallest detectable coupling",
           title="Minimum detectable effect rises with smoothness", tag="C")
    + base())

assemble([(3.05,[(render(pA,3.45,3.05,"P_A"),3.45),(render(pB,3.47,3.05,"P_B"),3.47)]),
          (2.85,[(render(pC,7.00,2.85,"P_C"),7.00)])], "Figure7")
print()
print(g.round(3).to_string(index=False))
print("\nMinimum detectable coupling at 80% power:")
print(mde.round(3).to_string(index=False))
