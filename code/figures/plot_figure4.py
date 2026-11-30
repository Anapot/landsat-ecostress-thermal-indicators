"""Extract validated Figure 4 tables and plot them. Plotting alone needs only the local CSVs."""
from pathlib import Path
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
GROUPS = dict(ecostress_morning=47, landsat_morning=62, ecostress_afternoon=37,
              ecostress_evening=15, ecostress_night=13)
LABELS = ["ECOSTRESS\nmorning", "Landsat\nmorning", "ECOSTRESS\nafternoon",
          "ECOSTRESS\nevening", "ECOSTRESS\nnight*"]
CLEAN_LABELS = [label.rstrip("*") for label in LABELS]
VALIDATION = ROOT / "08_RSASE_final_scientific_validation"
ANALYSIS6 = ROOT / "outputs/rsase_analysis_06"
ANALYSIS5 = ROOT / "outputs/rsase_analysis_05_final"


def ordered(d):
    return d.set_index("model_key").loc[list(GROUPS)].reset_index()


def panel_a(ax):
    d = pd.read_csv(OUT/"figure4a_loyo.csv")
    stats = d.groupby("model_key").positive_contrast.agg(["sum","size"]).reindex(GROUPS)
    bars = ax.bar(np.arange(5), stats["sum"]/stats["size"], width=.53, color="white", edgecolor="black")
    ax.bar_label(bars, labels=[f"{n}/{m}" for n,m in zip(stats["sum"],stats["size"])], padding=2)
    ax.set(ylim=(0,1.15), yticks=[0,.5,1], ylabel="Positive held-out\nyears (%)")
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.set_title("(a)  Held-out years", loc="left", weight="bold")


def panel_b(ax):
    l = ordered(pd.read_csv(OUT/"figure4b_loso.csv"))
    r = ordered(pd.read_csv(OUT/"figure4b_resampling.csv"))
    x = np.arange(5)
    ax.scatter(x-.12,l.jaccard_median, facecolor="white",edgecolor="black",marker="o",
               label="Scene P90 hotspots vs HF from remaining scenes")
    ok = r.meaningful_resampling
    ax.scatter(x[ok]+.12,r.loc[ok,"class_2_jaccard_common_median"],color="black",marker="D",s=19,
               label="EA-only, 13-scene subset vs full set")
    ax.annotate("N/A*", (4.12,.09),ha="center",fontsize=7.5)
    ax.set(ylim=(0,1),yticks=[0,.25,.5,.75,1],ylabel="Median Jaccard")
    ax.set_title("(b)  Sensitivity to scene selection", loc="left",weight="bold")
    ax.legend(frameon=False,loc="upper center",ncol=2,fontsize=7.5,columnspacing=1.6)


def panel_c(ax):
    x = np.arange(5)
    for shift,name,label,hatch in [(-.16,"support","75% observation support","//"),
                                   (.16,"selection","Top 5% selection","..")]:
        d = ordered(pd.read_csv(OUT/f"figure4c_{name}_sensitivity.csv"))
        ax.bar(x+shift,d.retained_pct,width=.29,color="white",edgecolor="black",hatch=hatch,label=label)
    ax.set(ylim=(0,113),yticks=[0,25,50,75,100],ylabel="Baseline EA-only\ncells retained (%)")
    ax.set_title("(c)  Sensitivity to support and ranking thresholds", loc="left",weight="bold")
    ax.legend(frameon=False,loc="lower right",bbox_to_anchor=(1.0,1.005),ncol=2,fontsize=7.5,
              borderaxespad=0)


def style(ax,index):
    ax.set(xlim=(-.55,4.55),xticks=np.arange(5),xticklabels=LABELS if index<2 else [*LABELS[:-1],"ECOSTRESS\nnight"])
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#e2e2e2",linewidth=.5)


def render(clean_only=False, annual_only=False):
    fonts = Path(os.environ.get("WINDIR", "C:/Windows"))/"Fonts"
    for name in ("arial.ttf","arialbd.ttf"):
        if (fonts/name).exists():
            font_manager.fontManager.addfont(fonts/name)
    family = "Arial" if any(f.name=="Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
    plt.rcParams.update({"font.family":family,"font.size":8,"axes.labelsize":8.5,"axes.titlesize":9.5,
                         "pdf.fonttype":42,"svg.fonttype":"none","axes.linewidth":.65,"hatch.linewidth":.55})
    if annual_only:
        render_annual()
        return
    if clean_only:
        render_clean()
        return
    panels = [("Figure4a_LOYO",panel_a),("Figure4b_SceneSensitivity",panel_b),
              ("Figure4c_ThresholdSensitivity",panel_c)]
    notes = ["* Night: 13 scenes; four of seven contributing years have one scene.",
             "* Night: the 13-scene subset equals the full group (13 of 13)."]
    for i,(name,draw) in enumerate(panels):
        fig,ax = plt.subplots(figsize=(190/25.4,55/25.4))
        fig.subplots_adjust(left=.115,right=.98,top=.86,bottom=.27 if i<2 else .22)
        draw(ax)
        style(ax,i)
        if i<2:
            fig.text(.115,.04,notes[i],fontsize=7.4)
        save(fig,name)
    fig,axs = plt.subplots(3,1,figsize=(190/25.4,155/25.4))
    fig.subplots_adjust(left=.115,right=.98,top=.95,bottom=.095,hspace=.85)
    for i,((_,draw),ax) in enumerate(zip(panels,axs)):
        draw(ax)
        style(ax,i)
    fig.text(.115,.012,notes[0]+" The night group has no reduced-sample test (13 of 13).",fontsize=7.4)
    save(fig,"Figure4_Robustness")


def render_clean():
    fig, ax = plt.subplots(figsize=(190/25.4,66/25.4))
    fig.subplots_adjust(left=.12,right=.98,top=.95,bottom=.21)
    panel_a(ax)
    style(ax, 0)
    ax.set_title("",loc="left")
    ax.set_xticklabels(CLEAN_LABELS)
    save(fig,"Figure4a_LOYO_BW_no_title")

    fig, ax = plt.subplots(figsize=(190/25.4,70/25.4))
    fig.subplots_adjust(left=.12,right=.98,top=.96,bottom=.32)
    panel_b(ax)
    style(ax, 1)
    ax.set_title("",loc="left")
    ax.set_xticklabels(CLEAN_LABELS)
    ax.texts[0].set_text("N/A")
    for points in ax.collections:
        for x,y in points.get_offsets():
            ax.annotate(f"{y:.3f}",(x,y),xytext=(0,5),textcoords="offset points",
                        ha="center",va="bottom",fontsize=8)
    ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.27),ncol=2,fontsize=8)
    save(fig,"Figure4b_SceneSensitivity_BW_no_title")

    fig, ax = plt.subplots(figsize=(190/25.4,77/25.4))
    fig.subplots_adjust(left=.18,right=.975,top=.96,bottom=.32)
    groups = np.arange(5)
    for shift,key,label,hatch in [(-.17,"support","75% support (vs 50%)","//"),
                                 (.17,"selection","Top 5% (vs top 10%)","..")]:
        data = ordered(pd.read_csv(OUT/f"figure4c_{key}_sensitivity.csv"))
        bars = ax.barh(groups+shift,data.retained_pct,height=.30,facecolor="white",
                       edgecolor="black",linewidth=.75,hatch=hatch,label=label)
        ax.bar_label(bars,fmt="%.2f%%",padding=3,fontsize=8)
    ax.set(xlim=(0,112),xticks=range(0,101,20),yticks=groups,yticklabels=CLEAN_LABELS,
           xlabel="Baseline EA-only cells retained (%)")
    ax.invert_yaxis()
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#e2e2e2",linewidth=.5)
    ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.27),ncol=2,fontsize=8)
    save(fig,"Figure4c_ThresholdSensitivity_BW_no_title")


def render_annual():
    annual = pd.read_csv(OUT / "figure4a_loyo.csv")
    contrast = "p90_difference_vs_near_cutoff_c"
    assert len(annual) == 37 and annual[contrast].notna().all()
    assert not annual.duplicated(["model_key", "held_out_year"]).any()
    np.testing.assert_array_equal(
        annual.groupby("model_key").positive_contrast.sum().reindex(GROUPS), [8, 3, 8, 4, 7]
    )
    fig, axes = plt.subplots(1, 5, sharey=True, figsize=(190/25.4, 72/25.4))
    fig.subplots_adjust(left=.09, right=.985, bottom=.27, top=.96, wspace=.22)
    for ax, group, label in zip(axes, GROUPS, CLEAN_LABELS):
        data = annual.loc[annual.model_key.eq(group)]
        single = data.comparable_scenes.eq(1)
        ax.axhline(0, color="#565656", linewidth=.75, linestyle="--", zorder=1)
        for mask, face in [(~single, "black"), (single, "white")]:
            ax.scatter(data.loc[mask, "held_out_year"], data.loc[mask, contrast],
                       facecolors=face, edgecolors="black", linewidth=.8, s=20, zorder=2)
        ax.set(xlim=(2017.55, 2025.45), ylim=(-1.4, 1.4),
               xticks=[2018, 2021, 2025], xticklabels=["2018", "2021", "2025"],
               xlabel=label)
        ax.set_yticks([-1, -.5, 0, .5, 1])
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=2.5)
    axes[0].set_ylabel("Held-out P90 contrast (°C)")
    handles = [plt.Line2D([], [], marker="o", linestyle="none", markeredgecolor="black",
                         markerfacecolor=face, markersize=4.5, label=label)
               for face, label in [("white", "1 comparable scene"), ("black", "2+ comparable scenes")]]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.54, .025),
               ncol=2, frameon=False)
    save(fig, "Figure4a_LOYO_AnnualContrasts_BW_no_title")


def save(fig,stem):
    for ext in ("pdf","svg","png"):
        fig.savefig(OUT/f"{stem}.{ext}",dpi=600,facecolor="white")
    plt.close(fig)



