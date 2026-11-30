# Apply to another city

## Required satellite data and preparation

The transferable analysis begins with raw or locally archived native scenes. For Landsat 8/9, obtain Collection 2 Level-2 Tier 1 products containing `ST_B10`, `QA_PIXEL` and `QA_RADSAT`. For ECOSTRESS, obtain L2T LSTE v002 scenes containing `LST`, `QC`, `cloud` and `water`. Keep the product identifier, acquisition timestamp, platform or orbit, processing version and source URL or catalogue identifier in a provenance table.

Prepare each scene before aggregation. For Landsat, reject finite-value failures, non-positive thermal DN, QA_PIXEL fill, dilated cloud, cirrus, cloud, cloud shadow, snow and water, and any nonzero QA_RADSAT value. Apply the Landsat Collection 2 thermal scale and offset and store Celsius. For ECOSTRESS, reject NoData or non-finite LST and invalid required QA layers, keep only `QC & 3 == 0`, `cloud == 0` and `water == 0`, and convert the archived Kelvin LST to Celsius. Do not mix the quality masks or scale factors between sensors.

Use one dated municipal boundary polygon for the city and document its source, date, CRS and identifier. For a portable Zenodo workflow, an OpenStreetMap administrative-boundary relation or another openly licensed boundary source can be used. Validate the geometry and retain the exact extract or download reference. Calculate the area in an equal-area CRS. A scene enters the inventory only when the area of valid quality-screened native LST pixel footprints intersecting that polygon is at least 50% of the polygon area. The denominator is the complete polygon. Raster bounding boxes, clipped rectangular extents and the number of valid grid cells cannot replace this calculation. Retain `municipal_area_m2`, `valid_area_m2`, `coverage_fraction` and an explicit exclusion reason for every candidate scene.

Resolve near-coincident products before counting scenes. Match ECOSTRESS archive timestamps to native catalogue granules and record orbit, native scene, tile, build and iteration. Native tile multiplicity is one observation. Product versions from one overpass should follow one documented rule, such as retaining the highest verified processing version, and excluded versions must remain in the audit. Landsat identity should include platform, WRS path and acquisition date. The example unified workflow is in `unified_coverage/` and its detailed rule is in `unified_coverage/README.txt`.

This example shows the configuration and commands for another study area. Supply real thermal data for that area. The transferable workflow starts at screened cell-level median LST. Its arithmetic is tested, with no empirical validation in a second city.

1. Create a folder called `city_work` and copy `config/another_city.example.json` to `city_work/city_config.json`.
2. Put your projected square grid and study-area polygon in `city_work/inputs/`. The grid must contain unique string `cell_id` values and intersect the supplied study boundary. Use a metre-based projected CRS. Preselect the analytical grid before running.
3. Prepare `city_scene_inventory.csv` with `scene_id,model_key`, one unique scene per row. Start with UTC timestamps, convert to the city's IANA time zone, and assign each record to the configured civil-time group. The input group column is authoritative. The configuration's time labels document your grouping choice.
4. Prepare `city_scene_cells.parquet` or CSV with `grid_id,scene_id,lst_median_c,valid`. Each row contains the spatial median of screened LST pixels assigned to that analytical cell in that scene, in °C. The validity flag is boolean. Missing combinations may be omitted. Quality and coverage filtering must be complete before running this workflow.

For example, for a city in UTM zone 31N using 100 m cells and a single afternoon group, set `crs` to `EPSG:32631`, `groups` to `["afternoon"]`, and `timezone` to the city's civil time zone. Set `spatial_percentile` and `temporal_percentile` to 0.90 to follow the Ljubljana indicator definitions. With 20 scenes and `support = 0.50`, each cell needs at least 10 valid scenes to enter the ranked comparisons. With `rank_fraction = 0.10`, the top ceiling of 10% of eligible cells is selected for each indicator, with ascending cell ID breaking ties.

```powershell
New-Item -ItemType Directory -Force city_work/inputs
Copy-Item config/another_city.example.json city_work/city_config.json
# Supply the input files and edit city_config.json first.
python run_reproduction.py --city city_work/city_config.json
```

The run creates `city_work/city_indicator_outputs/indicators.parquet` and `complementarity.csv`. Join the grid to the table using `cell_id = grid_id` to map it. All configured input paths are relative to the configuration directory. Use `spatial_percentile` for the within-scene HF threshold and `temporal_percentile` for EA. The city command produces the core indicators and complementarity. The example records settings available to researchers who extend the supplied robustness modules. The Ljubljana fitted models, validation scores and scene-resampling configuration are study-specific.

For environmental predictors in a new city, use a dated OpenStreetMap extract for roads, waterways, parks, land use and other vector features, together with openly licensed raster products for imperviousness or tree cover when available. Preserve the source date, attribution, licence, coordinate reference system, resolution and processing script. OSM is portable across countries, but derived databases must still follow the applicable ODbL terms. GAM, LightGBM and SHAP are optional extensions and require a complete city-specific predictor table.
