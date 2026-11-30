"""Render revised manuscript-linked thermal and robustness figures."""
from pathlib import Path
import sys

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"code/figures"))
from render_figures import ORDER, maps, save
from plot_figure8 import panel as transect_panel, legend as transect_legend
from plot_figure6 import GROUPS as TRANSECT_GROUPS

LABELS = ["ECOSTRESS\nmorning","Landsat\nmorning","ECOSTRESS\nafternoon","ECOSTRESS\nevening","ECOSTRESS\nnight"]


def robustness(path,target):
    loyo=pd.read_csv(path/"loyo_annual.csv").query("category == 'EA only'")
    loso=pd.read_csv(path/"loso.csv")
    samples=pd.read_csv(path/"tables/06_sample_size_sensitivity.csv").query(
        "n_sampled == 13 and experiment == 'scene_subset_without_replacement'")
    retention=pd.read_csv(path/"ea_only_threshold_retention.csv")
    fig,axes=plt.subplots(3,1,figsize=(8,7),layout="constrained",sharex=True)
    x=np.arange(len(ORDER))
    annual=loyo.groupby("model_key").positive.agg(["sum","size"]).reindex(ORDER)
    bars=axes[0].bar(x,annual["sum"]/annual["size"],color="#0072b2",width=.5)
    axes[0].bar_label(bars,labels=[f"{p}/{n}" for p,n in zip(annual["sum"],annual["size"])])
    axes[0].set(ylim=(0,1.12),ylabel="Share of positive years",title="(a) Held-out years")
    axes[1].plot(x-.12,loso.groupby("model_key").jaccard.median().reindex(ORDER),"o",label="LOSO")
    axes[1].plot(x+.12,samples.set_index("model_key").class_2_jaccard_common_median.reindex(ORDER),"D",
                 label="EA-only, 13-scene subsets")
    axes[1].set(ylim=(0,1),ylabel="Median Jaccard",title="(b) Scene selection")
    axes[1].legend()
    for offset,support,rank,label in [(-.17,.75,.1,"75% support"),(.17,.5,.05,"Top 5% cells")]:
        data=retention.loc[retention.support_fraction.eq(support)&retention.selection_fraction.eq(rank)]
        axes[2].bar(x+offset,data.set_index("model_key").retained_pct.reindex(ORDER),.3,label=label)
    axes[2].set(ylim=(0,105),ylabel="EA-only cells retained (%)",
                title="(c) Support and rank thresholds",xticks=x,xticklabels=LABELS)
    axes[2].legend()
    save(fig,target,"Figure4_robustness")

    fig,ax=plt.subplots(figsize=(8,3.7),layout="constrained")
    ax.boxplot([loso.loc[loso.model_key.eq(g),"jaccard"].dropna() for g in ORDER])
    ax.set(ylim=(0,1),ylabel="Jaccard similarity",xticks=x+1,xticklabels=LABELS)
    save(fig,target,"Figure5D_LOSO")

    summary=pd.read_csv(path/"loso_threshold_summary.csv").query(
        "support_fraction == .5 and scene_definition == 'original_full_threshold'")
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    for group,label,color in zip(ORDER,LABELS,plt.rcParams["axes.prop_cycle"].by_key()["color"]):
        for definition,style in (("matched","-"),("fixed10","--")):
            frame=summary.loc[summary.model_key.eq(group)&summary.hf_definition.eq(definition)]
            ax.plot(frame["quantile"]*100,frame.jaccard_median,ls=style,marker="o",color=color,
                    label=label.replace("\n"," ") if definition=="matched" else None)
    ax.set(ylim=(0,1),xticks=[85,90,95],xlabel="Scene spatial percentile",ylabel="Median Jaccard")
    ax.legend(title="Solid: matched | dashed: fixed 10%")
    save(fig,target,"Figure5E_threshold_sensitivity")


def representative(path,target,grid):
    source=path/"representative_scene.parquet"
    if not source.is_file():
        return
    d=grid.join(pd.read_parquet(source).set_index("grid_id"),on="cell_id",validate="1:1")
    points=d.geometry.centroid
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout="constrained")
    options=[(d.scene_hot.fillna(2),["#eee","#d55e00","#999"],["Other","Hotspot","Missing"],"(a) Scene P90"),
             (d.loo_hf.where(d.eligible),None,None,"(b) Remaining-scene HF"),
             (d.agreement_class,["#eee","#d55e00","#0072b2","#512a83","#999"],
              ["Neither","Scene only","HF only","Both","Insufficient"],"(c) Agreement")]
    for ax,(values,palette,labels,title) in zip(axes,options):
        if palette:
            cmap=ListedColormap(palette)
            norm=BoundaryNorm(np.arange(len(palette)+1)-.5,len(palette))
        else:
            cmap,norm="viridis",None
        plot=ax.scatter(points.x,points.y,c=values,cmap=cmap,norm=norm,marker="s",s=1,
                        linewidths=0,rasterized=True)
        bar=fig.colorbar(plot,ax=ax,orientation="horizontal",fraction=.055,
                         ticks=range(len(palette)) if palette else None)
        if labels:
            bar.ax.set_xticklabels(labels,fontsize=7)
        ax.set(title=title,aspect="equal")
        ax.set_axis_off()
    save(fig,target,"Figure5ABC_representative_scene")


def transect(path,target):
    profile=pd.read_csv(path/"transect_profile.csv").rename(
        columns={"distance_start_m":"d_start_m","distance_end_m":"d_end_m"})
    counts=pd.read_csv(path/"indicator_complementarity.csv").set_index("model_key").scenes
    groups={g:(label,key,int(counts[g]),color,style)
            for g,(label,key,_,color,style) in TRANSECT_GROUPS.items()}
    fig,axes=plt.subplots(3,1,figsize=(7.5,7))
    fig.subplots_adjust(left=.16,right=.97,top=.93,bottom=.14,hspace=.75)
    for index,(ax,kind) in enumerate(zip(axes,("TA","EA","HF"))):
        transect_panel(ax,profile,kind,groups,profile.d_end_m.max(),index==0)
        ax.set_title(f"({chr(97+index)}) {ax.get_title(loc='left').split(' ',1)[1]}",loc="left")
    transect_legend(fig,groups,.02)
    save(fig,target,"Figure8_thermal_profiles")


def main():
    for city in ("Ljubljana","Maribor"):
        path=HERE/"results"/city
        target=path/"figures"
        target.mkdir(exist_ok=True)
        grid=gpd.read_file(path/"grid.gpkg")
        maps(path,target,grid,2)
        maps(path,target,grid,3)
        robustness(path,target)
        if city=="Ljubljana":
            representative(path,target,grid)
            transect(path,target)


if __name__=="__main__":
    main()
