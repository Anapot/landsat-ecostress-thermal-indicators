# Manuscript reproduction guide

The definitive manuscript file was unavailable in the checked workspace. The numbering and titles below follow the supplied section mapping and identifiable project figures. Exact panel plate placement, caption revisions and unpublished final table numbering need editorial confirmation.

| Section or output | Inputs and implementation | Command and expected output |
|---|---|---|
| §3.1, §4.1 and observation table | Original QA source references and screened inputs in `01_satellite_observations`; package checks the scene inventory. Raster-to-cell processing is archival at package entry | `--check` or `--section 4.1`; 174 records and five groups, 44/18/112 by sensor |
| §3.2, §4.2 and Figure 2 | Archived cell medians → `indicators.py` → `render_figures.py`; scene anomalies, temporal quantiles and inclusive spatial thresholds | `--section 4.2` regenerates numerical data; `--figure 2` generates a standalone map redraw |
| §3.3, §4.3 and Figure 3 | Core exact ranks and original tie rule; each indicator selects the upper decile in the common eligible domain | `--section 4.3` reproduces tables and classes; `--figure 3` redraws maps. Extra cells versus TA are 429, 814, 274, 508, 867 in group order |
| §3.4 and Figure 4 | `robustness.py`, original `loyo.py`, archived figure tables and adapted `plot_figure4.py` | `--section 3.4` recalculates primary results, `--figure 4` renders archived figure tables. Positive LOYO years 8/8, 3/8, 8/8, 4/6 and 7/7 |
| §3.4 and Figure 5 | Screened LST, original LOSO reference, archived representative-scene cells and P85/P90/P95 thresholds | `--figure 5` recomputes primary LOSO and redraws panel D in `figures/Figure5D_LOSO_Jaccard.*`. The A–C maps and E threshold curves are standalone redraws from archived inputs |
| §3.5 and §4.4, Table 4 | Weights and held-out predictions, `verify_models.py` | `--section 4.4` produces `table4_verified.csv`, all ten performance rows checked against the archived article table |
| Figure 6 | 20 shared predictor ranks, two GAM spline terms, `plot_figure6.py` | `--section 4.4` verifies ranks and fitted curves. `--figure 6` draws the archived layout from verified figure inputs |
| Figure 7 | Buffered spatial OOF TreeSHAP alternative with archived fold baselines and bins; local hash-holdout data also retained separately | `--figure 7` redraws the verified spatial OOF alternative. Exact provenance of the unavailable assembled manuscript Figure 7 remains unresolved |
| §3.6, §4.5 and Figure 8 | Frozen route, 48 cells and archived predictor profile; `verify_transect.py` and `plot_figure8.py` | `--section 4.5` verifies contrasts. `--figure 8` produces standalone profiles and the current combined thermal version. The external oblique panel was unavailable |
| Figure 1 | Final study-area figure assembly unavailable; boundary and grid bundled | `--figure 1` records the unavailable assembly without inventing a replacement |

All commands are arguments to `python run_reproduction.py`. File output is under `reproduced_outputs/`. Saved reference tables and verification QA snapshots are provenance sources, not substitute observation records.
