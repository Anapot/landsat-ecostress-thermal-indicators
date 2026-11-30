Unified municipal-polygon coverage revision

Run from the reproducibility package directory with its scientific Python
environment. The revised analysis uses the bundled audited scene-cell inputs.

  python unified_coverage/run.py --all
  python unified_coverage/render.py
  python -m unittest discover -s tests -v

The commands write only under unified_coverage/results. The original package
entry point and its archived inputs reproduce the original manuscript separately.
To rebuild the revised scene-cell inputs from the project archive, run
python unified_coverage/prepare.py with GDAL Python bindings available. This
optional step requires the Landsat_RAW and ECOSTRESS archive directories and
their original QA utilities from the surrounding research workspace.

Municipal boundaries

The archived unified revision uses a single fixed boundary per municipality
across 2018–2025, with its source and date recorded in the result metadata.
For a portable Zenodo application, provide a dated openly licensed municipal
boundary, preferably an OpenStreetMap administrative-boundary relation or a
national open boundary source, and record the relation or layer identifier,
extract date, CRS and licence. Environmental predictors are prepared from
dated OpenStreetMap extracts and openly licensed raster products. The existing
Ljubljana–Maribor revision retains its original boundary provenance for
traceability and is not silently relabelled as an OSM result.
https://www.e-prostor.gov.si/dostopi/javni-dostop/storitve/

Scene coverage and grid summaries

The geographic scope for all four city–sensor combinations is the full
municipal polygon. Its area in the ETRS89-LAEA equal-area projection
(EPSG:3035) is the denominator for every scene. The numerator sums areas
of intersection of quality-screened valid pixel footprints with that polygon.
Pixel footprints use transformed native pixel corners, and boundary pixels
contribute their intersecting fractions. Uncovered territory, masked water,
cloud, NoData and other rejected pixels stay in the denominator. Screening
uses an inclusive 0.5 threshold on the unrounded ratio.

Both cities use the original Landsat Collection 2 Level-2 ST_B10 calibration
and QA_PIXEL bits 0,1,2,3,4,5,7 plus QA_RADSAT=0 and positive finite thermal DN.
ECOSTRESS archived Kelvin LST is screened with finite/NoData checks for all
required layers, QC lowest two bits zero, cloud=0 and water=0, then converted
to Celsius. Positional alignment of temperature and QA layers is required.
Archive timestamps are assessed in Europe/Ljubljana local civil time for
1 June through 1 September inclusive in 2018–2025.

The indicator grid is aligned to 100 m EPSG:3794 coordinates. A grid cell
enters the domain when its centre is inside the official boundary. At partial
boundary cells, only quality-screened native pixel centres inside the
municipality contribute to the unweighted cell LST median. The original
cell geometry stays square. Cells without eligible pixels have no observation.
There is no interpolation or imputation. The scene-area screen is independent
of the analytical centre rule. The hotspot domain requires finite values and
at least half the selected overpasses per group. The final TA, EA and HF
rankings select exactly ceil(10% of eligible cells) with a deterministic cell
ID tie break, using the same algorithm and parameters in both municipalities.

Overpass identities

The selected unit is one qualified product per verified overpass per
municipality. Landsat identity is platform, WRS path and UTC acquisition
date in the archive, which covers paths 190/191 and row 028. ECOSTRESS
identity is orbit. The local tiled export timestamp is first matched to
the native granule filename, then to the exact catalogue start truncated
to a UTC second if no filename matches. Native tile multiplicity does not
create additional observations. All candidate granules must agree on the
orbit. Where the catalogue lists several versions for an archive timestamp,
the local raster still represents one identified pass. The audit records
the version ambiguity and all matching granules. Qualifying records with
unverified orbit identity are tabulated and excluded.

Within one native scene, the highest verified eligible build and then iteration
take precedence, ahead of unresolved versions. If several eligible native scenes cover a municipality
from an orbit, use highest valid municipal coverage, then stable scene ID.
Products are neither averaged nor counted twice. For the 14 June 2019
pair, orbit 05328 / native scene 012 has two iterations. The exact CMR
granule IDs, tiles, start and end times appear in inputs/cmr_crosswalk.csv
and the source records in inputs/cmr. The CMR extraction requested product
ECO_L2T_LSTE version 002 over bounds 14.35,45.87,15.83,46.65, from 31 May
through 2 September UTC for each observation year. The local LST archive
defines the candidate observations, with CMR used for product provenance.
https://cmr.earthdata.nasa.gov/search/granules.json

Output coverage

Each municipality has scene_audit.csv, scene_inventory.csv, scene_cells.parquet,
an inventory lineage table, annual and sensor summaries, thermal values,
hotspot membership and comparisons, support/rank sensitivity, EA-only
retention, 200-draw resampling with the original seed and sample sizes,
LOSO including P85/P90/P95, and full-width and narrower-clock-band LOYO.
Availability and the minimum training requirement can restrict folds or
draw sizes. All covered area fields are square metres and coverage_fraction
is a ratio. Missing required layers have unknown area. A known extent
with no overlap has measured coverage zero.

The overall comparison and historical numerical changes are in results.
The revised Ljubljana temperature profile uses the original transect route.
Archived GAM, LightGBM and TreeSHAP results have the original Ljubljana
inventory provenance and are separate from the revised thermal analyses.
