# Database description

This package contains three linked layers of information. The scene inventory describes each satellite observation and its screening decision. The scene–cell observation tables contain one row for every valid scene and 100 m cell combination. The indicator tables contain the final TA, EA, HF and complementarity results derived from those observations.

## 1. Satellite scene inventory

`scene_inventory.csv` has one row per retained observation. `scene_audit.csv` has one row per candidate archive record, including records that failed coverage, lacked required layers, fell outside the raster extent or were removed as a duplicate overpass.

| Field | Meaning | Units or coding |
|---|---|---|
| `scene_id` | Stable archive acquisition identifier | ECOSTRESS `YYYYMMDDTHHMMSS`; Landsat product identifier |
| `model_key` | Local-time observation group | `landsat_morning`, `ecostress_morning`, `ecostress_afternoon`, `ecostress_evening`, `ecostress_night` |
| `year` | Local acquisition year | Integer |
| `utc_time`, `local_time` | Acquisition timestamps used for filtering and grouping | ISO timestamp or clock time |
| `source` | Source raster or archive basename | Text |
| `municipal_area_m2` | Area of the official municipality polygon | m², equal-area calculation |
| `valid_area_m2` | Area covered by quality-screened valid native LST footprints inside the polygon | m² |
| `coverage_fraction` | `valid_area_m2 / municipal_area_m2` | 0–1, unrounded for screening |
| `valid_cells` | Number of 100 m cells with at least one valid native pixel | Count |
| `status` | Screening and duplicate decision | `included`, `below_50_percent`, `outside_raster_extent`, `missing_required_layer`, `same_overpass_duplicate`, `overpass_unverified` |
| `overpass_id` | Satellite overpass identity | Landsat platform/path/date or ECOSTRESS orbit |
| `native_scene`, `build`, `iteration` | Native product identity where available | Text or integer |
| `native_granules` | CMR granule identifiers used for ECOSTRESS provenance | Semicolon-separated text |

The denominator is always the full dated municipal polygon. For the currently archived unified revision, the boundary provenance is recorded in `unified_coverage/inputs/gurs_obcine.geojson`. A portable Zenodo application should supply an openly licensed boundary polygon, such as a dated OpenStreetMap administrative-boundary relation, and record its source relation, extract date, CRS and licence in the city configuration. Environmental predictor preparation should use dated OSM extracts and openly licensed raster products rather than Slovenia-specific geodetic layers.

## 2. Quality-screened scene–cell observations

`scene_cells.parquet` has the composite key `scene_id, grid_id` and is joined to `grid.gpkg` through `grid_id = cell_id`.

| Field | Meaning | Units or coding |
|---|---|---|
| `scene_id` | Inventory observation identifier | Text |
| `grid_id` | 100 m analytical cell identifier | Text |
| `lst_median_c` | Median of valid native LST pixels assigned to the cell | °C |
| `lst_mean_c` | Mean of valid native LST pixels, retained for modelling-compatible inputs where available | °C |
| `valid_pixel_count` | Number of valid native LST pixels assigned to the cell | Count |
| `valid` | Whether the row is eligible for the indicator calculation | Boolean |

There is no interpolation or imputation. A missing scene–cell combination means that no usable quality-screened LST observation was available for that cell in that scene. The 100 m grid is a spatial analysis device. The 50% scene coverage rule is calculated from native pixel footprint area over the municipality and is not a requirement that 50% of grid cells be observed.

## 3. Thermal indicator tables

`indicator_cell_membership.parquet` has one row per `model_key, grid_id`.

| Field | Meaning | Units or coding |
|---|---|---|
| `TA_c` | Temporal median of scene-relative LST anomalies | °C |
| `EA_c` | Temporal 90th percentile of scene-relative LST anomalies | °C |
| `HF` | Fraction of valid scenes in which the cell reaches the scene spatial 90th percentile | 0–1 |
| `valid_observations` | Number of valid scene observations for that cell | Count |
| `membership_code` | Complementarity class | 1 TA only, 2 EA only, 3 TA+EA, 4 HF only, 5 TA+HF, 6 EA+HF, 7 all three, 8 insufficient support |

The eligible domain requires finite TA, EA and HF and at least `ceil(0.5 × number of retained scenes)` valid observations. The upper decile uses `ceil(0.10 × eligible cells)`, with stable cell ID ordering for ties. `indicator_complementarity.csv` reports Jaccard values, shared-core counts, EA-only counts, additional cells relative to TA and the common-domain percentages.

## 4. Robustness and spatial comparison tables

`loso.csv` compares each held-out scene hotspot footprint with hotspot frequency calculated from the remaining scenes. `loyo_scenes.csv` and `loyo_annual.csv` use year-held-out training classes and report the EA-only contrast against the near-cutoff control cells. `support_and_rank_sensitivity.csv` varies minimum observation support and selected rank fraction. `tables/06_sample_size_repetitions.csv` contains the 200 seeded scene-subset repetitions for each configured sample size. `spatial_rank_agreement.csv` contains cell-level correlations and Kendall rank agreement. `transect_profile.csv` and `transect_sections.csv` retain the revised Ljubljana transect summaries.

## 5. Provenance and reuse

The files in `data/` and `local_only/` are the article reproduction inputs and may have different redistribution status. The `unified_coverage/` outputs are the revised municipal-polygon analysis. Source scene archives are not silently regenerated by the application command. A new city must provide its official boundary, scene inventory, quality-screened native layers, a 100 m grid and the corresponding scene–cell observation table. `APPLY_TO_ANOTHER_CITY.md` describes the entry-point schema. GAM, LightGBM and TreeSHAP require environmental predictor tables and model inputs that are not produced by the TA/EA/HF workflow alone.
