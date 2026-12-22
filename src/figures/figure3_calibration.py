import os, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter
from plotnine import *
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
DPI=300; W=180/25.4; G=0.05; FONT="Liberation Sans"
os.makedirs(".panels", exist_ok=True)
S = pd.read_csv("null_simulation.csv")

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

# --- A: two independent smooth fields
rng = np.random.default_rng(3); R=C=60
def field(s):
    f = gaussian_filter(rng.standard_normal((R,C)), sigma=s, mode="wrap")
    return (f-f.mean())/f.std()
A1, A2 = field(1.5), field(1.5)
df = pd.concat([
    pd.DataFrame({"r":np.repeat(np.arange(R),C),"c":np.tile(np.arange(C),R),
                  "v":A1.ravel(),"Field":"Field A (simulated state)"}),
    pd.DataFrame({"r":np.repeat(np.arange(R),C),"c":np.tile(np.arange(C),R),
                  "v":A2.ravel(),"Field":"Field B (simulated myeloid)"})])
pA=(ggplot(df,aes("c","r",fill="v"))+geom_tile()
    +scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,name="z")
    +facet_wrap("~Field")+coord_equal()
    +labs(x="",y="",title="Independent fields, each spatially smooth",tag="A")+base()
    +theme(axis_text=element_blank(), axis_ticks_major=element_blank(),
           panel_grid=element_blank(), legend_position="right"))

# --- B: false positive rate vs autocorrelation
g = S.groupby("sigma").apply(lambda d: pd.Series({
        "morans_I": d.morans_I.median(),
        "Naive permutation": (d.p_naive<0.05).mean()*100,
        "Torus shift": (d.p_torus<0.05).mean()*100,
        "n_eff": 1+1/(d.sd_torus.median()**2)}), include_groups=False).reset_index()
L = g.melt(id_vars=["sigma","morans_I","n_eff"], value_vars=["Naive permutation","Torus shift"],
           var_name="Null model", value_name="fpr")
pB=(ggplot(L,aes("morans_I","fpr",color="Null model",shape="Null model"))
    +geom_hline(yintercept=5, linetype="dashed", color="black", size=0.7)
    +geom_line(size=1.0)+geom_point(size=3.0, stroke=0.5)
    +scale_color_manual(values={"Naive permutation":"#C0392B","Torus shift":"#5B8FC9"})
    +scale_shape_manual(values=["o","^"])
    +scale_y_continuous(limits=(0,100))
    +annotate("text", x=0.52, y=9.5, label="nominal 5%", size=8, family=FONT)
    +labs(x="Moran's $I$ of the simulated fields", y="False positive rate (%)",
          title="Naive testing is miscalibrated under autocorrelation", tag="B")
    +base()+theme(legend_position=(0.70,0.45), legend_title=element_blank()))

# --- C: effective sample size collapse
pC=(ggplot(g,aes("morans_I","n_eff"))
    +geom_hline(yintercept=R*C, linetype="dotted", color="black", size=0.7)
    +geom_line(size=1.0,color="#2CA02C")+geom_point(size=3.0,stroke=0.5,fill="#2CA02C",color="black")
    +scale_y_log10()
    +annotate("text", x=0.48, y=4200, label=f"n = {R*C} spots", size=8, family=FONT)
    +labs(x="Moran's $I$", y="Effective sample size", title="Effective sample size collapses", tag="C")
    +base())

assemble([(2.90,[(render(pA,7.00,2.90,"S_A"),7.00)]),
          (3.05,[(render(pB,3.45,3.05,"S_B"),3.45),(render(pC,3.47,3.05,"S_C"),3.47)])], "FigureSim")
print()
print(g.round(3).to_string(index=False))
