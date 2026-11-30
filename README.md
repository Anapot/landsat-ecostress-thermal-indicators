# Ljubljana Landsat–ECOSTRESS reproducibility package

## What the package uses and how the indicators are produced

The package uses Landsat 8/9 Collection 2 Level-2 `ST_B10`, `QA_PIXEL` and `QA_RADSAT`, together with ECOSTRESS L2T LSTE v002 `LST`, `QC`, `cloud` and `water` layers. The analysis period is 1 June through 1 September, inclusive, for 2018–2025. UTC acquisition times are converted to the local time zone before assigning the observation groups.

Landsat preparation keeps finite positive thermal values, removes fill, dilated cloud, cirrus, cloud, cloud shadow, snow, water and radiometric saturation. ECOSTRESS preparation keeps finite LST with valid required layers, `QC & 3 = 0`, `cloud = 0` and `water = 0`, then converts Kelvin to Celsius. A scene is retained only when quality-screened valid native pixel footprints cover at least 50% of the official municipal polygon area. The polygon area is the denominator for both sensors and both cities. Raster bounding boxes and rectangular cutouts are not used as the denominator.

Valid native pixels are assigned to a projected 100 × 100 m grid in EPSG:3794. Scene coverage uses native pixel-footprint intersections with the municipal polygon, including partial boundary pixels. Cell temperature is the unweighted median of valid native pixels assigned to that cell and scene. Cells need observations in at least half of the scenes in their group for the common ranking domain.

For each scene, the city-wide median cell temperature is subtracted from every observed cell. TA is the temporal median of scene anomalies. EA is the temporal 90th percentile. HF is the fraction of observed scenes in which a cell reaches the within-scene 90th-percentile anomaly. The upper 10% is selected separately for TA, EA and HF. The workflow then calculates Jaccard similarities, the shared core, EA-only cells, additional cells beyond TA, support/rank sensitivity, scene resampling, LOSO and LOYO. These calculations are performed independently for each municipality, so Maribor does not use a Ljubljana temperature reference.

See [DATA_DOWNLOAD_GUIDE.md](DATA_DOWNLOAD_GUIDE.md) for the exact Landsat and ECOSTRESS products, official download services, required layers and preparation rules. See [DATA_DESCRIPTION.md](DATA_DESCRIPTION.md) for the database structure, field definitions, missing-value rules and provenance requirements. The original article inventory remains available for exact article reproduction. The unified municipal-polygon revision is in `unified_coverage/` and preserves the original outputs.

## Zenodo release scope

The package can be published on Zenodo after the release review described in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md). The release should include code, configuration, metadata, checksums, documentation and data for which redistribution rights are confirmed. Restricted boundary files, source satellite archives, model binaries and third-party reference material should be omitted with documented provenance and download instructions unless permission is confirmed. The Zenodo record should state which inputs are bundled and whether the release is intended for article reproduction, application to another city, or both.

Computational companion to *Multi-Temporal Urban Surface Heating from Landsat and ECOSTRESS: Indicator Complementarity, Robustness, and Environmental Associations*. This local package uses the article's original 174-record inventory (44 Landsat 8, 18 Landsat 9 and 112 ECOSTRESS) and its common 100 m analytical grid. The broader 196-record ECOSTRESS inventory is a separate sensitivity analysis.

## Quick start on Windows

In PowerShell, open this package directory. Use Python 3.12 and an environment dedicated to the package:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python run_reproduction.py --check
python -m unittest discover -s tests -v
```

If PowerShell blocks activation, call `.\.venv\Scripts\python.exe` in place of `python`. The archived layout renderers use a locally available Arial font or fall back to DejaVu Sans. Fonts are supplied by the operating system or Matplotlib.

## Reproduce Ljubljana

```powershell
python run_reproduction.py --all
```

The command verifies input checksums and counts, recalculates the original numerical indicator and robustness results, verifies model tables and transect statistics, and redraws available figures. It writes to `reproduced_outputs/`. The output status CSV distinguishes new calculations, verified archived intermediates, and unavailable components.

| Aim | Command |
|---|---|
| Check files and schemas | `python run_reproduction.py --check` |
| Recalculate indicators from cell observations | `python run_reproduction.py --section 3.2` |
| Reproduce manuscript tables | `python run_reproduction.py --tables` |
| Verify model performance | `python run_reproduction.py --section 4.4` |
| Reproduce one graph | `python run_reproduction.py --figure 5` |
| Regenerate plots | `python run_reproduction.py --figures` |
| Re-run the 200-draw scene resampling | `python run_reproduction.py --all --full-resampling` |

Allow several minutes, depending on CPU and storage, and a few GB of working RAM. The optional resampling repeats every sampled fit of the indicator classifications and can take longer. Use the bundled original intermediate tables for the standard one-command run. See [the manuscript mapping](MANUSCRIPT_REPRODUCTION_GUIDE.md) and [the verification report](REPRODUCIBILITY_REPORT.md).

## Apply to another city

Follow [the worked configuration example](APPLY_TO_ANOTHER_CITY.md), then run:

```powershell
python run_reproduction.py --city path/to/city_config.json
```

Use your own screened scene–cell median LST records, grid, boundary and scene-group inventory. TA is the temporal median of anomalies relative to each scene's city-wide median. EA is the temporal upper percentile of those anomalies. HF is the fraction of observed scenes in which a cell meets the within-scene spatial percentile threshold. The separate exact-size indicator classification uses a configured rank fraction and a common observation-support domain.

`data/` contains scientific inputs and reference tables, `local_only/` contains restricted or rights-pending geodata, model assets, and reference source text, `code/` contains the runnable modules, `config/` contains the modelled study settings, and `metadata/` contains manifests and provenance. Treat the whole package as local pending release review. [Sources](DATA_SOURCES.md) · [Dictionary](DATA_DICTIONARY.md) · [Rights](THIRD_PARTY_LICENSES.md).

## Copyright
Copyright (c) 2026 University of Ljubljana, Faculty of Civil and Geodetic Engineering (UL FGG) and the authors

## Citation
Potočnik Buhvald, A., Zavodnik Lamovšek, A., & Oštir, K. (2026). Reproducible Landsat–ECOSTRESS Thermal Indicators for Urban Areas (Version v1.0.0) [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.24681286
