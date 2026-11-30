# Public GitHub release contents

The GitHub repository is the code and documentation repository. It should contain the files below and exclude local archives, restricted inputs and unrelated environmental-model outputs.

## Include

- `README.md`
- `DATA_DOWNLOAD_GUIDE.md`
- `DATA_DESCRIPTION.md`
- `DATA_DICTIONARY.md`
- `DATA_SOURCES.md`
- `APPLY_TO_ANOTHER_CITY.md`
- `MANUSCRIPT_REPRODUCTION_GUIDE.md`
- `REPRODUCIBILITY_REPORT.md`
- `CITATION.cff`
- `GITHUB_SETUP.md`
- `ZENODO_RELEASE_CHECKLIST.md`
- `LICENSE` once the code licence is approved
- `requirements.txt`
- `run_reproduction.py`
- `code/`
- `config/`
- `tests/`
- `metadata/` after checking that it contains no local paths or restricted material
- small, explicitly approved example CSV files

## Keep out of GitHub

- raw `Landsat_RAW/` and `ECOSTRESS/` archives
- `local_only/`
- `reproduced_outputs/`
- `unified_coverage/results/`
- parquet and GeoPackage observation stores unless deliberately released as a separate Zenodo data archive
- `data/06_environmental_models/`
- `data/07_transect/`
- Figure 6/7 environmental and SHAP data
- credentials, tokens, temporary files and machine-specific paths

The current `.gitignore` implements these exclusions. GitHub Desktop should show the ignored files as excluded. Before the first commit, inspect the changed-file list and ensure that only the intended code and documentation are staged.

## Data archive relationship

If the derived scene–cell tables are legally publishable and useful for exact reproduction, publish them as a separate Zenodo data archive and link that DOI from this GitHub repository. The GitHub software repository then remains small and portable, while Zenodo stores the versioned analytical inputs. The README must state which commands require the separate data archive.
