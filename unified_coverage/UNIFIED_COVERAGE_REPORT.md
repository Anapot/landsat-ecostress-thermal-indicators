# Unified municipal-polygon coverage revision

The revised outputs use one criterion for both cities and both sensors. A scene passes when the area of quality-screened valid native LST pixel footprints intersecting the official GURS municipality polygon is at least 50% of that polygon area. The area denominator is calculated in EPSG:3035. Boundary pixels contribute their partial intersection area. Masked pixels, missing pixels and territory outside the raster remain in the denominator.

The fixed GURS boundary snapshot is `inputs/gurs_obcine.geojson`, using municipality 61 for Ljubljana and 70 for Maribor. The boundary lineage is in `results/boundary_lineage.csv`. The previous Ljubljana analysis polygon differs from the official snapshot by 3.042 km² of symmetric difference. The previous Maribor polygon differs by 0.001 km².

## Revised inventory

The revised selected inventory contains 62 Landsat morning, 72 ECOSTRESS morning, 76 ECOSTRESS afternoon, 22 ECOSTRESS evening and 25 ECOSTRESS night records for Ljubljana. Maribor contains 28 Landsat morning, 73 ECOSTRESS morning, 89 ECOSTRESS afternoon, 22 ECOSTRESS evening and 31 ECOSTRESS night records. The full audit, including every excluded record and its reason, is in each city's `scene_audit.csv`. `inventory_lineage.csv` records the earlier screen and the revised polygon fraction.

The two 14 June 2019 ECOSTRESS records are the same orbit 05328 and native scene 012. The build/iteration 02 product at `20190614T144128` is retained. The one-second-later iteration 01 record at `20190614T144129` is recorded as `same_overpass_duplicate` and is excluded from the main inventory. It is not merged into an average. The exact granules and CMR metadata are in `inputs/cmr_crosswalk.csv`.

## Recalculated analyses

TA, EA and HF were recomputed from the revised cell-by-scene tables. Each city's anomaly reference and 90th-percentile hotspot thresholds are calculated from that city's own eligible cells. Upper-decile selection, Jaccard similarity, shared core and EA-only classes use the same code and thresholds in both cities. The revised package also recalculates spatial rank agreement, 60 support/rank scenarios, 200-draw scene resampling, LOSO P85/P90/P95 sensitivity and LOYO. Narrow clock-band LOYO is included where the group has enough records.

The comparison is in `results/ljubljana_maribor_by_group.csv`. Historical changes are in `results/historical_numeric_changes.csv` and spatial changes in Ljubljana are in `results/Ljubljana/historical_spatial_changes.csv`. Revised thermal maps are in each city's `figures` directory. The Ljubljana transect is recalculated in `results/Ljubljana/transect_*`.

GAM, LightGBM and TreeSHAP were not refit. Their archived results remain based on their original Ljubljana modelling inventory and are not presented as revised municipal-polygon model results.

## Reproduction and tests

From the package directory, run `python unified_coverage/run.py --all` to recalculate both municipalities, `python unified_coverage/render.py` for revised figures, and `python -m unittest discover -s tests -v` for the package and unified-coverage tests. The original entry point and original outputs remain untouched.
