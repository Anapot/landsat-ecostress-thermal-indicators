# Data dictionary

| Dataset | Keys and meaning | Units, missing values and space |
|---|---|---|
| `01_satellite_observations/scene_inventory.csv` | One row per scene; `model_key` identifies group. `acquisition_date` preserves the archived UTC date and `local_acquisition_date` gives the civil date corresponding to `local_time`. Sensor, product, WRS path/row where available and archived raster basename are retained | ISO-style dates and clock times; fractions on 0–1, `coverage_pct` on 0–100; blank sensor-specific fields are unavailable |
| `01_satellite_observations/*.parquet` | `grid_id,scene_id` key; `lst_median_c` for indicators, `lst_mean_c` for modelling; `valid`, pixel counts/share | °C; pixel counts and fractional share before cell-level screening; total count only when archived. Absent pairs have no valid cell observation |
| `local_only/grid_100m_mol.gpkg`, boundary | `cell_id` is stable across processing; boundary is MOL | EPSG:3794 grid, 100 m lattice. Original boundary source is geographic and is reprojected for analysis |
| `03_thermal_indicators/` | Cell indicators and 3-bit membership: TA=1, EA=2, HF=4; 0 eligible unselected; 8 insufficient support | TA/EA °C, HF proportion, blank values missing; cell coordinates EPSG:3794 |
| `04_hotspot_comparison/` | Held-out scene, spatial quantile, support, HF reference type, counts, Jaccard and related scores | 0–1 ratios; unavailable comparisons are missing |
| `05_robustness/` | Support and rank scenarios; per-repetition scene IDs and summary metrics; annual LOYO and clock-band data | Support and rank fractions 0–1, contrasts in °C; blank metrics lack a valid comparison |
| `06_environmental_models/` and `local_only/oof/` | Group, cell, fold, block, observed and predicted characteristic absolute LST, original weights and predictor specifications; archived feature attribution and residual diagnostics | °C, weights are valid-scene counts, R² dimensionless. Fold/block geometries EPSG:3794 |
| `local_only/model_inputs/`, `models/` and SHAP archives | Fit matrices, training masks, coefficient vectors, knots, booster text, original feature order, sample/observation identifiers | Model-input units in predictor metadata, response and SHAP in °C. Landsat-only predictors absent from ECOSTRESS |
| `07_transect/` and `local_only/transects.gpkg` | Frozen candidate route, zones, cell distances, cover, cell indicators and summary stats | Projected route EPSG:3794, distances m, TA/EA °C, HF proportion, 300 m cover % |
| `08_figure_data/` | Figure 4 contrasts/sensitivity, Figure 6 ranks and GAM curves, Figure 7 dependence bins and additivity | Curve changes or contributions °C, cover %, ranks/counts unitless; archived uncertainty fields retain their original meanings |

The grid origin is reported by `--check`. The data retain the 2018–2025 analytical selection and a stable cell order for random draws. The per-file source registry records original filenames, hashes and whether an input was copied or extracted.
