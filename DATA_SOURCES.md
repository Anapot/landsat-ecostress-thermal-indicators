# Data sources and access

| Source | Product or role | Access and reconstruction |
|---|---|---|
| USGS Landsat | Landsat 8/9 Collection 2 Level-2 Tier 1 surface temperature and spectral products. Stable product IDs appear in the inventory | USGS EarthExplorer. Download the matching L2SP package and use ST_B10 and the documented QA inputs |
| NASA ECOSTRESS | Tiled ECO_L2T_LSTE.002 float Kelvin clipping inputs supplied the original cleaned series | NASA Earthdata and CMR. Match timestamp, tile and product iteration before treating an export as equivalent. The exact historical export request is unavailable |
| MOL / project | Municipal analysis boundary and Model 1 100 m grid | Local supplied copies in the rights-review directory; consult the study's stewardship team for the authorised source route |
| OpenStreetMap | Portable road, water, land-use, park and administrative-boundary layers for environmental preparation and city transfer | Download a dated regional extract, retain the OSM attribution and source timestamp, and follow ODbL requirements |
| Copernicus and other openly licensed raster products | Optional imperviousness, water and canopy/tree-cover inputs | Record the exact product version, resolution, licence and permitted derived-data use |
| Article analytical outputs | Screened LST, model fits, derived grids and figures | Copied or extracted from existing verified study files. See `metadata/source_file_provenance.csv` and the audit snapshots |

Scene timestamps are preserved from the archives. UTC was converted with Europe/Ljubljana civil-time rules; all retained acquisitions had summer UTC+02:00. Historical date query parameters and exact native ECOSTRESS product iteration provenance are incomplete. The local QA audit distinguishes the original rectangle-based ECOSTRESS retention rule from municipal polygon coverage used for reporting. The portable environmental workflow is designed around dated OpenStreetMap extracts and openly licensed raster products, rather than Slovenia-specific geodetic layers.
