# Data download and preparation guide

This guide lists the data required for the thermal-indicator workflow. The package does not redistribute complete Landsat or ECOSTRESS archives. Download the original products from their official services, retain the product identifiers and timestamps, and run the quality-screening workflow before creating the scene–cell table.

## Landsat 8 and Landsat 9

Download Collection 2 Level-2 Science Products, Tier 1, from USGS EarthExplorer or the USGS Landsat access services.

Source documentation:

- Collection 2 Level-2 products: https://www.usgs.gov/landsat-missions/landsat-collection-2-level-2-science-products
- Product search and download: https://www.usgs.gov/faqs/how-do-i-search-and-download-landsat-collection-2-data-products
- QA_PIXEL and QA_RADSAT definitions: https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands

For each scene, retain these files from the product archive:

| Required layer | Role |
|---|---|
| `*_ST_B10.TIF` | Surface-temperature digital numbers |
| `*_QA_PIXEL.TIF` | Fill, cloud, shadow, snow and water screening |
| `*_QA_RADSAT.TIF` | Radiometric saturation screening |
| `*_MTL.txt` | Acquisition date, scene-centre time, platform and product metadata |

The workflow keeps finite positive `ST_B10` values. It rejects QA_PIXEL bits 0, 1, 2, 3, 4, 5 and 7 and requires `QA_RADSAT == 0`. It converts the retained thermal DN with the Collection 2 ST_B10 scale and offset implemented in the package. Landsat scenes are assigned to the morning group using local civil time.

The inventory must retain the complete product ID, platform, WRS path and row, date, UTC time, local time, source URL and download date. Do not identify two products as different observations unless their platform, path, date and acquisition identity support that decision.

## ECOSTRESS

Download ECOSTRESS Tiled Land Surface Temperature and Emissivity Instantaneous L2 Global 70 m V002 from NASA Earthdata or LP DAAC. The relevant collection is `ECO_L2T_LSTE.002`.

Source documentation:

- ECOSTRESS data access: https://ecostress.jpl.nasa.gov/data/
- ECOSTRESS tiled L2 V002 catalogue: https://catalog.data.gov/dataset/ecostress-tiled-land-surface-temperature-and-emissivity-instantaneous-l2-global-70-m-v002
- ECOSTRESS L2 user guide: https://lpdaac.usgs.gov/documents/1574/ECOL2_User_Guide_V2.pdf
- NASA Earthdata search: https://search.earthdata.nasa.gov/
- NASA CMR granule search: https://cmr.earthdata.nasa.gov/search/granules.json

For each granule or tiled scene, retain these aligned layers:

| Required layer | Role |
|---|---|
| `ECO_L2T_LSTE.002_LST_*.tif` | Surface temperature, archived in Kelvin or product-defined units |
| `ECO_L2T_LSTE.002_QC_*.tif` | Retrieval quality |
| `ECO_L2T_LSTE.002_cloud_*.tif` | Cloud mask |
| `ECO_L2T_LSTE.002_water_*.tif` | Water mask |

The workflow requires finite LST and valid values in all required layers, then keeps `QC & 3 == 0`, `cloud == 0` and `water == 0`. It converts the retained LST to Celsius according to the product encoding documented in the acquisition manifest. Before screening, verify that all four layers have identical raster dimensions, CRS, transform and pixel alignment.

Use native CMR metadata to record the granule ID, orbit, native scene, tile, build, iteration, `time_start`, `time_end`, Earthdata ID and source query. Tile multiplicity is not a multiplicity of observations. Near-coincident products from the same orbit must follow one documented version rule. The exact granule crosswalk is part of the audit for the Ljubljana–Maribor revision.

## Municipal boundary and grid

Provide one dated, openly licensed municipal boundary for the target city. An OpenStreetMap administrative-boundary relation or another openly licensed boundary source can be used. Store the relation or layer identifier, extract date, CRS, attribution and licence. Reproject the polygon to an equal-area CRS for coverage calculations and to a metre-based projected CRS for the grid.

Create a 100 × 100 m grid with stable string `cell_id` values. The scene inclusion denominator is the complete municipal polygon area. A scene passes when the area of valid native LST pixel footprints intersecting the polygon is at least 50% of that area. This rule is applied before TA, EA, HF, classification or robustness analysis.

## Expected prepared inputs

The transferable entry point requires:

1. `scene_inventory.csv` with one row per retained scene and `model_key`.
2. `scene_cells.parquet` with `scene_id`, `grid_id`, `lst_median_c`, `valid` and optional pixel-support fields.
3. `grid.gpkg` with unique `cell_id` geometries in a projected metre-based CRS.
4. `boundary.gpkg` or GeoJSON with the target municipal polygon.
5. A scene audit containing every candidate, its valid area, municipal area, coverage fraction and exclusion reason.

The exact schema and indicator definitions are in [DATA_DESCRIPTION.md](DATA_DESCRIPTION.md) and [DATA_DICTIONARY.md](DATA_DICTIONARY.md).
