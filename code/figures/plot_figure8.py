"""Extract and render the four analytical profiles for Figure 8."""
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, StrMethodFormatter
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
MODEL = ROOT / "Model1/data/interim"
ARCHIVE = ROOT / "outputs/rsase_lst_transect_landcover"
ROUTE = ARCHIVE / "spatial_data/transects.gpkg"
FIG6 = Path(__file__).with_name("plot_figure6.py")
FIELDS = {"TA_c": "median_scene_anomaly_c", "EA_c": "p90_scene_anomaly_c", "HF": "hot_frequency"}
PREDICTORS = ["impervious_300m_pct", "tree_cover_300m_pct"]
PANELS = {
    "TA": ("Figure8b_TA", "(b) Typical thermal anomaly (TA)", "Typical thermal anomaly,\nTA (°C)"),
    "EA": ("Figure8c_EA", "(c) Upper-tail thermal anomaly (EA)", "Upper-tail thermal anomaly,\nEA (°C)"),
    "HF": ("Figure8d_HF", "(d) Hotspot frequency (HF)", "Hotspot frequency, HF"),
    "Environmental": ("Figure8e_EnvironmentalCover", "(e) Environmental characteristics along the transect",
                      "Cover within 300 m (%)"),
}
ZONES = {"park": "#ebf2ea", "transition": "#f2f2f2", "impervious": "#f6f0e5"}
ZONE_LABELS = {"park": "Park", "transition": "Urban transition", "impervious": "Impervious section"}
COVER = {
    "impervious_300m_pct": ("#444444", "Impervious surface cover within 300 m"),
    "tree_cover_300m_pct": ("#008764", "Tree cover within 300 m"),
}


def compare(actual, expected, tolerance=1e-9):
    np.testing.assert_allclose(actual, expected, atol=tolerance, rtol=0, equal_nan=True)


def legend(fig, groups, y):
    handles = [Line2D([], [], color=color, ls=line, lw=1.05, label=f"{name} ({count})")
               for name, _, count, color, line in groups.values()]
    fig.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(.5, y),
               frameon=False, fontsize=7, handlelength=2.8, columnspacing=1.4)


def panel(ax, profile, kind, groups, length, show_zone_names):
    _, title, ylabel = PANELS[kind]
    cells = profile.loc[profile.model_key.eq(next(iter(groups)))]
    edges = np.r_[cells.d_start_m.iloc[0], cells.d_end_m]
    for zone, group in cells.groupby("zone", sort=False):
        start, end = group.d_start_m.iloc[0], group.d_end_m.iloc[-1]
        ax.axvspan(start, end, facecolor=ZONES[zone], edgecolor="none", zorder=0)
        if show_zone_names:
            ax.text((start + end) / 2, 1.045, ZONE_LABELS[zone], transform=ax.get_xaxis_transform(),
                    fontsize=6.6, ha="center", va="bottom", color="#404040")
    if kind == "Environmental":
        for feature, (color, label) in COVER.items():
            ax.stairs(cells[feature], edges, baseline=None, color=color, lw=1.08, label=label)
        ax.set_ylim(0, 100)
        ax.yaxis.set_major_locator(MultipleLocator(25))
    else:
        field = kind if kind == "HF" else kind + "_c"
        if kind == "HF":
            ax.set_ylim(0, 1)
            ax.yaxis.set_major_locator(MultipleLocator(.25))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:.2f}"))
        else:
            ax.axhline(0, color="#666666", lw=.55, zorder=1.8)
            ax.yaxis.set_major_locator(MultipleLocator(2))
        for group, (_, _, _, color, line) in groups.items():
            values = profile.loc[profile.model_key.eq(group), field]
            ax.stairs(values, edges, baseline=None, color=color, linestyle=line, lw=1.03)
    tick_positions = list(range(0, 3001, 500)) + [length]
    ax.set(xticks=tick_positions, xticklabels=[str(round(x)) for x in tick_positions],
           xlabel="Distance along transect (m)", ylabel=ylabel, xlim=(0, length))
    ax.set_title(title, loc="left", fontsize=8.6, fontweight="bold", pad=15 if show_zone_names else 5)
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", color="#d9d9d9", linewidth=.4)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", labelsize=7, length=2.6, pad=2)


def verify_and_save(fig, axes, name, length):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in axes:
        assert ax.get_xlim() == (0, length)
        bounds = ax.get_tightbbox(renderer)
        assert bounds.x0 >= 0 and bounds.y0 >= 0 and bounds.x1 <= fig.bbox.x1 and bounds.y1 <= fig.bbox.y1
    for upper, lower in zip(axes, axes[1:]):
        assert not upper.yaxis.label.get_window_extent(renderer).overlaps(
            lower.yaxis.label.get_window_extent(renderer))
    for item in fig.legends:
        bounds = item.get_window_extent(renderer)
        assert bounds.x0 >= 0 and bounds.y0 >= 0 and bounds.x1 <= fig.bbox.x1 and bounds.y1 <= fig.bbox.y1
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)


def render(profile, length):
    style = runpy.run_path(str(FIG6))
    style["typography"]()
    groups = style["GROUPS"].copy()
    _, *other = groups["landsat_morning"]
    groups["landsat_morning"] = ("Landsat 8/9 morning", *other)
    profile = profile.rename(columns={"distance_start_m": "d_start_m", "distance_end_m": "d_end_m"})
    width = 190 / 25.4
    left, right = .150, .968
    for kind, (filename, _, _) in PANELS.items():
        with_legend = kind in ("HF", "Environmental")
        fig = plt.figure(figsize=(width, (60 if with_legend else 52) / 25.4))
        bottom = .34 if kind == "HF" else (.29 if with_legend else .23)
        ax = fig.add_axes((left, bottom, right-left, .79-bottom))
        panel(ax, profile, kind, groups, length, kind == "TA")
        if kind == "HF":
            legend(fig, groups, .015)
        elif kind == "Environmental":
            fig.legend(*ax.get_legend_handles_labels(), ncol=2, loc="lower center",
                       bbox_to_anchor=(.5, .02), frameon=False, fontsize=7.4)
        verify_and_save(fig, [ax], filename, length)

    mm = 148
    fig = plt.figure(figsize=(width, mm / 25.4))
    axes = []
    for label, (kind, bottom) in zip("abc", [("TA", 107), ("EA", 66), ("HF", 25)]):
        ax = fig.add_axes((left, bottom/mm, right-left, 29/mm))
        panel(ax, profile, kind, groups, length, kind == "TA")
        title = PANELS[kind][1].split(" ", 1)[1]
        ax.set_title(f"({label}) {title}", loc="left", fontsize=8.6, fontweight="bold",
                     pad=15 if kind == "TA" else 5)
        axes.append(ax)
    legend(fig, groups, .025)
    compare([ax.get_position().bounds[0] for ax in axes], np.full(3, left))
    compare([ax.get_position().bounds[2] for ax in axes], np.full(3, right-left))
    verify_and_save(fig, axes, "Figure8_Profiles", length)
    print(f"Verified {len(profile)} rows, 48 grid cells and {length:.9f} m of transect.")


