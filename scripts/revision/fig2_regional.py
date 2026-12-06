"""Draws Fig. 2 (C9orf72 regional association plots, points coloured by LD r2 with rs2453555 in 1000 Genomes EUR).
Expects globals TR (dict: panel label -> DataFrame with rsid, pos, p), LEAD, LP, W and optionally r2 (rsid -> r2).
"""
import numpy as np, matplotlib.pyplot as plt
try:
    apply_figure_style
except NameError:
    def apply_figure_style(font=None, sizes=(8, 8, 7)):
        plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [font or "Arial", "DejaVu Sans"], "font.size": sizes[0],
                             "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})
    def panel_letter(ax, letter, dx=-0.18, dy=1.02):
        ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", va="bottom", ha="left")
from matplotlib.lines import Line2D
def draw_fig2(TR, r2=None, out="revision/Fig2.tif", dpi=600, preview=None):
    apply_figure_style(font="Liberation Sans", sizes=(8, 8, 7))
    plt.rcParams["mathtext.fontset"]="custom"; plt.rcParams["mathtext.rm"]="Liberation Sans"; plt.rcParams["mathtext.it"]="Liberation Sans:italic"
    n=len(TR); fig, axes = plt.subplots(n, 1, figsize=(3.46, 1.2*n+0.5), sharex=True)
    bins=[0,0.2,0.4,0.6,0.8,1.01]; cols=["#2c7bb6","#80cdc1","#bdbdbd","#fdae61","#d7191c"]
    for k,(ax,(lab,d)) in enumerate(zip(axes,TR.items())):
        y=-np.log10(d.p.astype(float)); x=d.pos/1e6
        if r2 is not None:
            rr=d.rsid.map(r2)
            c=[("#e0e0e0" if np.isnan(v) else cols[np.searchsorted(bins, v, side="right")-1]) for v in rr]
        else: c="#4d4d4d"
        ax.scatter(x,y,s=4,c=c,lw=0,rasterized=True)
        L=d[d.rsid==LEAD]
        if len(L): ax.scatter(L.pos/1e6,-np.log10(L.p.astype(float)),s=26,marker="D",facecolor="#7b3294",edgecolor="black",lw=0.5,zorder=5)
        ax.set_ylabel(r"$-\log_{10}P$"); ax.text(0.01,0.97,lab,transform=ax.transAxes,va="top",fontsize=7)
        ax.set_ylim(0,max(y.max()*1.55,3)); ax.axvline(LP/1e6,color="0.7",lw=0.5,ls=":",zorder=0)
        panel_letter(ax,"abcdefg"[k],dx=-0.22,dy=1.0)
    axes[-1].set_xlabel("Chromosome 9 position (Mb, GRCh38)")
    axes[-1].set_xlim((LP-W)/1e6,(LP+W)/1e6)
    h=[Line2D([],[],marker="D",ls="",mfc="#7b3294",mec="k",ms=4.5,label="rs2453555 (ALS lead variant)")]
    if r2 is not None:
        h=[Line2D([],[],marker="o",ls="",color=c,ms=3.5,label=l) for c,l in zip(cols,["<0.2","0.2–0.4","0.4–0.6","0.6–0.8","≥0.8"])]+h
    fig.legend(handles=h,title=("$r^2$ with rs2453555 (1000 Genomes EUR)" if r2 is not None else None),loc="upper center",
               ncol=2 if r2 is not None else 1,bbox_to_anchor=(0.55,0.01),frameon=False,fontsize=7,title_fontsize=7)
    fig.savefig(out,dpi=dpi,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"} if out.endswith(".tif") else None)
    if preview: fig.savefig(preview,dpi=170,bbox_inches="tight")
    chk=render_check(fig,bbox_inches="tight",final_width_in=3.46,min_pt=7); print({k:v for k,v in chk.items() if v})
    plt.close(fig)
