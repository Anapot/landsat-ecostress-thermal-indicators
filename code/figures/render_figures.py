"""Render manuscript-linked figures from package-local analytical and saved inputs."""
from pathlib import Path
import runpy
import shutil

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import numpy as np
import pandas as pd

ORDER=["ecostress_morning","landsat_morning","ecostress_afternoon","ecostress_evening","ecostress_night"]
MAP_CLASSES = [
    ("TA_c", [-3,-2,-1,1,2,3], ["#2b83ba","#7bccc4","#c7e9b4","#ffffbf","#fdae61","#f46d43","#d7191c"],
     ["≤−3","−3 to −2","−2 to −1","−1 to 1","1 to 2","2 to 3",">3"], "TA (°C)"),
    ("EA_c", [0,1,2,3,4,5], ["#fff1d8","#fed9a2","#fdb574","#fb8751","#ed5b3c","#d93223","#b30000"],
     ["<0","0 to 1","1 to 2","2 to 3","3 to 4","4 to 5",">5"], "EA (°C)"),
    ("HF", [.1,.25,.5,.75], ["#ffffb2","#fecc5c","#fd8d3c","#f03b20","#bd0026"],
     ["0–.10","to .25","to .50","to .75",">.75"], "HF"),
]


def save(fig,directory,name):
    for ext in ("pdf","png","svg"):
        fig.savefig(directory/f"{name}.{ext}",dpi=400,bbox_inches="tight",facecolor="white")
    plt.close(fig)


def maps(out, target, grid, number):
    cells=pd.read_parquet(out/"indicator_cell_membership.parquet")
    centers=grid.set_index("cell_id").geometry.centroid
    cells=cells.join(centers.x.rename("x"),on="grid_id").join(centers.y.rename("y"),on="grid_id")
    if number==2:
        fig,axes=plt.subplots(3,5,figsize=(13,7),layout="constrained")
        for row,(field,edges,palette,labels,title) in enumerate(MAP_CLASSES):
            for col,group in enumerate(ORDER):
                subset=cells.loc[cells.model_key.eq(group)]
                ax=axes[row,col]
                values=subset[field].to_numpy()
                classes=np.searchsorted(edges,values,side="left").astype(float)
                if field=="EA_c":
                    classes[values==0]=1
                classes[~np.isfinite(values)]=np.nan
                plot=ax.scatter(subset.x,subset.y,c=classes,s=.55,marker="s",cmap=ListedColormap(palette),
                                norm=BoundaryNorm(np.arange(len(palette)+1)-.5,len(palette)),
                                linewidths=0,rasterized=True)
                ax.set_aspect("equal"); ax.set_axis_off()
                if row==0: ax.set_title(group.replace("_"," "),fontsize=8)
            bar=fig.colorbar(plot,ax=axes[row,:],fraction=.025,ticks=np.arange(len(labels)),label=title)
            bar.ax.set_yticklabels(labels,fontsize=6)
        name="Figure2_thermal_indicator_maps"
    else:
        colors=["#efefef","#d55e00","#0072b2","#cc79a7","#009e73","#e69f00","#56b4e9","#522987","#999999"]
        fig,axes=plt.subplots(2,3,figsize=(10,6),layout="constrained")
        for group,ax in zip(ORDER,axes.flat):
            subset=cells.loc[cells.model_key.eq(group)]
            plot=ax.scatter(subset.x,subset.y,c=subset.membership_code,s=.6,marker="s",
                cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,9.5),9),linewidths=0,rasterized=True)
            ax.set_aspect("equal"); ax.set_axis_off(); ax.set_title(group.replace("_"," "),fontsize=9)
        axes.flat[-1].set_axis_off()
        bar=fig.colorbar(plot,ax=axes.ravel().tolist(),ticks=list(range(9)),fraction=.025)
        bar.ax.set_yticklabels(["None","TA only","EA only","TA + EA","HF only","TA + HF","EA + HF","All three","Insufficient"])
        name="Figure3_indicator_membership_maps"
    save(fig,target,name)


def dependence(root,target):
    points=pd.read_parquet(root/"local_only/verified_spatial_oof_shap.parquet",
        columns=["model_key","impervious_300m_pct","tree_cover_300m_pct","shap__impervious_300m_pct","shap__tree_cover_300m_pct"])
    bins=pd.read_csv(root/"data/08_figure_data/figure7/spatial_shap_dependence_bins.csv").query("source == 'spatial_oof_all'")
    fig,axes=plt.subplots(2,5,figsize=(12,5),layout="constrained",sharex=True,sharey="row")
    for row,(term,label) in enumerate([("impervious_300m_pct","Impervious cover (%)"),("tree_cover_300m_pct","Tree cover (%)")]):
        for col,group in enumerate(ORDER):
            ax=axes[row,col]
            vals=points.loc[points.model_key.eq(group)]
            means=bins.loc[bins.model_key.eq(group)&bins.feature_name.eq(term)]
            ax.scatter(vals[term],vals["shap__"+term],s=1,alpha=.15,color="#0072B2",linewidths=0,rasterized=True)
            ax.plot(means.x_mean,means.mean_shap_c,color="#A83905",lw=1)
            ax.axhline(0,color=".5",lw=.6);ax.set_xlim(0,100)
            ax.set_xlabel(label,fontsize=8)
            if row==0: ax.set_title(group.replace("_"," "),fontsize=8)
            if col==0: ax.set_ylabel("SHAP contribution (°C)")
    save(fig,target,"Figure7_spatial_OOF_redraw")


def hotspot_components(root,target):
    """Redraw the representative-scene and threshold panels from archived inputs."""
    base=root/"data/04_hotspot_comparison"
    d=gpd.read_parquet(base/"representative_scene_maps.parquet")
    point=d.geometry.centroid
    fig,axes=plt.subplots(1,3,figsize=(10,3.3),layout="constrained")
    specifications=[
        (d.scene_hot.fillna(2),["#eeeeee","#d55e00","#9e9e9e"],["Other","Hotspot","Missing"],"(A) Scene P90"),
        (d.loo_hf.where(d.eligible),None,None,"(B) Remaining-scene HF"),
        (d.agreement_class,["#eeeeee","#d55e00","#0072b2","#512a83","#9e9e9e"],
         ["Neither","Scene only","HF only","Both","Insufficient"],"(C) Agreement"),
    ]
    for ax,(values,colors,labels,title) in zip(axes,specifications):
        if colors:
            scale=BoundaryNorm(np.arange(len(colors)+1)-.5,len(colors))
            image=ax.scatter(point.x,point.y,c=values,cmap=ListedColormap(colors),norm=scale,
                             s=2,marker="s",linewidths=0,rasterized=True)
            bar=fig.colorbar(image,ax=ax,orientation="horizontal",ticks=np.arange(len(colors)),fraction=.045)
            bar.ax.set_xticklabels(labels,fontsize=5.8)
        else:
            ax.scatter(point.x,point.y,s=2,c="#9e9e9e",marker="s",linewidths=0,rasterized=True)
            image=ax.scatter(point.x,point.y,c=values,cmap="viridis",vmin=0,vmax=1,
                             s=2,marker="s",linewidths=0,rasterized=True)
            fig.colorbar(image,ax=ax,orientation="horizontal",fraction=.045)
        ax.set_title(title,fontsize=9);ax.set_axis_off();ax.set_aspect("equal")
    save(fig,target,"Figure5ABC_Landsat_representative_scene")

    d=pd.read_csv(base/"fig05_E_threshold_sensitivity.csv")
    fig,ax=plt.subplots(figsize=(6.5,4),layout="constrained")
    for group,color in zip(ORDER,["#0072B2","#D55E00","#008764","#A54D85","#252525"]):
        for definition,style in (("matched","-"),("fixed10","--")):
            selected=d.loc[d.model_key.eq(group)&d.hf_definition.eq(definition)].sort_values("quantile")
            ax.plot(100*selected["quantile"],selected.jaccard_median,color=color,ls=style,marker="o",
                    label=group.replace("_"," ") if definition=="matched" else None)
    ax.set(xlabel="Scene spatial percentile",ylabel="Median Jaccard",ylim=(0,1),xticks=[85,90,95])
    ax.legend(fontsize=7)
    ax.text(.02,.03,"Solid: matched HF fraction  |  Dashed: fixed 10%",transform=ax.transAxes,fontsize=8)
    save(fig,target,"Figure5E_threshold_sensitivity")


def render(root,out,grid,number=None):
    target=out/"figures"
    target.mkdir(exist_ok=True)
    statuses=[]
    for n in ([number] if number else range(1,9)):
        print(f"Rendering Figure {n} from package-local sources")
        if n==1:
            statuses.append(("Figure 1 exact study-area assembly","not reproducible: final layout unavailable"))
            continue
        if n in (2,3):
            maps(out,target,grid,n)
            status="recomputed classifications/values; standalone map redraw"
        elif n==5:
            result=pd.read_csv(out/"loso_verified.csv")
            fig,ax=plt.subplots(figsize=(8,3.6),layout="constrained")
            ax.boxplot([result.loc[result.model_key.eq(g),"jaccard"].dropna() for g in ORDER])
            ax.set(ylim=(0,1),ylabel="Jaccard similarity",xticks=range(1,6),
                   xticklabels=[g.replace("_","\n",1) for g in ORDER])
            save(fig,target,"Figure5D_LOSO_Jaccard")
            hotspot_components(root,target)
            status="recomputed LOSO for D; A–C and E redrawn from archived intermediates"
        elif n==7:
            dependence(root,target)
            status="redrawn from independently archived spatial OOF intermediate"
        else:
            script=root/"code/figures"/f"plot_figure{n}.py"
            module=runpy.run_path(str(script))
            function=module["render"]
            function.__globals__["OUT"]=target
            if n in (4,6):
                for file in (root/f"data/08_figure_data/figure{n}").glob("*.csv"):
                    shutil.copy2(file,target/file.name)
                function()
            else:
                data=pd.read_csv(root/"data/07_transect/transect_profile_values.csv")
                function(data,data.distance_end_m.max())
            status="reproduced from archived plot tables using adapted original renderer"
        statuses.append((f"Figure {n}",status))
    return statuses
