"""Export and plot validated LightGBM attribution ranks and fitted GAM terms."""
import argparse
import json
import os
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
FIT = ROOT / "outputs/rsase_gam_shap_figures"
GROUPS = {
    "ecostress_morning": ("ECOSTRESS morning", "ECOSTRESS\nmorning", 47, "#0072B2", "-"),
    "landsat_morning": ("Landsat morning", "Landsat\nmorning", 62, "#D55E00", "--"),
    "ecostress_afternoon": ("ECOSTRESS afternoon", "ECOSTRESS\nafternoon", 37, "#008764", "-."),
    "ecostress_evening": ("ECOSTRESS evening", "ECOSTRESS\nevening", 15, "#A54D85", (0, (3, 2, 1, 2, 1, 2))),
    "ecostress_night": ("ECOSTRESS night", "ECOSTRESS\nnight", 13, "#252525", ":"),
}
LABELS = {
    "impervious_300m_pct": "Impervious cover (300 m)",
    "tree_cover_300m_pct": "Tree cover (300 m)",
    "elevation_mean": "Mean elevation",
    "slope_mean": "Mean slope",
    "distance_to_major_water_m": "Distance to major water",
    "distance_to_water_m": "Distance to water",
    "pct_local_impervious": "Local impervious cover",
    "water_300m_pct": "Water cover (300 m)",
    "sky_view_factor": "Sky-view factor",
    "built_volume_density_m3_m2": "Built volume density",
    "flat_area_share": "Flat-area share",
    "pct_high_vegetation": "High vegetation cover",
    "pct_water": "Local water cover",
    "pct_low_vegetation": "Low vegetation cover",
    "pct_cropland": "Cropland cover",
    "pct_wet_meadow": "Wet meadow cover",
    "building_height_mean_m": "Mean building height",
    "road_width_mean_m": "Mean road width",
    "road_width_p90_m": "Road width P90",
    "wide_road_share": "Wide-road share",
}
CURVES = [
    ("impervious_300m_pct","figure6_gam_impervious.csv","Figure6b_GAM_ImperviousCover",
     "(b)  Impervious surface cover","Impervious surface cover within 300 m (%)"),
    ("tree_cover_300m_pct","figure6_gam_tree_cover.csv","Figure6c_GAM_TreeCover",
     "(c)  Tree cover","Tree cover within 300 m (%)"),
]


def typography():
    for name in ("arial.ttf","arialbd.ttf"):
        p = Path(os.environ.get("WINDIR","C:/Windows"))/"Fonts"/name
        if p.exists():
            font_manager.fontManager.addfont(p)
    family = "Arial" if any(f.name=="Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
    plt.rcParams.update({"font.family":family,"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.labelsize":8.5,"axes.linewidth":.65})


def heat(fig,ax,data):
    matrix = data.pivot(index="predictor_label",columns="model_key",values="rank_among_shared_20")
    matrix = matrix.loc[data.predictor_label.drop_duplicates(),list(GROUPS)]
    cmap = LinearSegmentedColormap.from_list("importance",["#12566A","#88B0BA","#EAF3F4"])
    z = matrix.to_numpy()
    im = ax.pcolormesh(np.arange(6)-.5,np.arange(len(matrix)+1)-.5,z,
                       cmap=cmap,vmin=1,vmax=20,edgecolors="white",linewidth=.7)
    ax.invert_yaxis()
    for (i,j),value in np.ndenumerate(z):
        ax.text(j,i,str(int(value)),ha="center",va="center",fontsize=8,
                color="white" if value<=6 else "#182326")
    ax.set(xticks=range(5),xticklabels=[f"{s[1]}\n(n = {s[2]})" for s in GROUPS.values()],
           yticks=range(len(matrix)),yticklabels=matrix.index)
    ax.xaxis.tick_top()
    ax.tick_params(axis="both",length=0,pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("(a)  LightGBM predictor importance",loc="left",fontweight="bold",fontsize=10,pad=10)
    bar=fig.colorbar(im,ax=ax,pad=.023,fraction=.045,aspect=17,ticks=[1,5,10,15,20])
    bar.ax.invert_yaxis()
    bar.set_label("TreeSHAP rank\namong 20 shared predictors",fontsize=8)
    bar.outline.set_visible(False)
    bar.solids.set_rasterized(False)


def effect(ax,data,title,xlabel,limits):
    ax.axhline(0,color="#8c8c8c",linewidth=.65,zorder=1)
    for group,(label,_,_,color,line) in GROUPS.items():
        d=data.loc[data.model_key.eq(group)].sort_values("x_original")
        assert len(d)>0 and d.x_original.between(d.training_p05_pct,d.training_p95_pct).all()
        ax.plot(d.x_original,d.partial_effect_c,color=color,linestyle=line,lw=1.55)
    ax.set(xlim=(0,100),ylim=limits,xticks=[0,25,50,75,100],xlabel=xlabel)
    ax.set_title(title,loc="left",fontsize=10,fontweight="bold",pad=7)
    ax.spines[["right","top"]].set_visible(False)
    ax.grid(axis="y",color="#e4e4e4",linewidth=.5)
    ax.set_axisbelow(True)


def legend(fig):
    handles=[Line2D([],[],color=color,ls=line,lw=1.55,label=label)
             for label,_,_,color,line in GROUPS.values()]
    fig.legend(handles=[handles[i] for i in (0,3,1,4,2)],ncol=3,frameon=False,loc="lower center",bbox_to_anchor=(.5,.014),
               handlelength=2.65,columnspacing=1.2,fontsize=8)


def save(fig,stem):
    for ext in ("pdf","svg","png"):
        fig.savefig(OUT/f"{stem}.{ext}",dpi=600,facecolor="white")
    plt.close(fig)


def render():
    typography()
    ranks = pd.read_csv(OUT/"figure6_predictor_importance.csv")
    curves = [pd.read_csv(OUT/spec[1]) for spec in CURVES]
    values = np.concatenate([d.partial_effect_c.to_numpy() for d in curves])
    limits=(np.floor(values.min()-.15),np.ceil(values.max()+.15))
    fig=plt.figure(figsize=(190/25.4,150/25.4))
    g=fig.add_gridspec(2,2,left=.155,right=.964,top=.855,bottom=.17,hspace=.42,wspace=.22,
                      height_ratios=[1.15,1])
    heat(fig,fig.add_axes((.205,.565,.705,.29)),ranks)
    left=fig.add_subplot(g[1,0])
    right=fig.add_subplot(g[1,1],sharey=left)
    for ax,data,s in zip((left,right),curves,CURVES):
        effect(ax,data,s[3],s[4],limits)
    left.set_ylabel("Centred GAM contribution (°C)")
    right.tick_params(labelleft=False)
    legend(fig)
    save(fig,"Figure6_Environmental_Associations")
    fig,ax=plt.subplots(figsize=(190/25.4,83/25.4))
    fig.subplots_adjust(left=.205,right=.91,top=.76,bottom=.06)
    heat(fig,ax,ranks)
    save(fig,"Figure6a_LightGBM_Top10_Predictors")
    for spec,data in zip(CURVES,curves):
        fig,ax=plt.subplots(figsize=(190/25.4,81/25.4))
        fig.subplots_adjust(left=.10,right=.98,top=.87,bottom=.27)
        effect(ax,data,spec[3],spec[4],limits)
        ax.set_ylabel("Centred GAM contribution (°C)")
        legend(fig)
        save(fig,spec[2])



