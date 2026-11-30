# Zenodo release checklist

The package is technically ready for a Zenodo release of the code and derived analysis workflow. Complete the following release checks before making the record public.

1. Decide whether the record covers article reproduction, application to another city, or both. The current package supports both, while the original article outputs and the unified municipal-polygon revision remain in separate directories.
2. Review `THIRD_PARTY_LICENSES.md` and `metadata/file_manifest.csv`. Remove or replace any file whose owner has not confirmed redistribution rights.
3. For a portable release, use a dated openly licensed municipal boundary, such as an OpenStreetMap administrative-boundary relation, for the application workflow. Record the relation or layer identifier, extract date, CRS, attribution and licence. The archived Ljubljana–Maribor revision retains its original boundary provenance for traceability.
4. Confirm the redistribution status of source scene–cell tables, fitted model artifacts, OOF predictions, environmental layers and SHAP intermediates. Provider-accessible Landsat and ECOSTRESS scenes do not automatically grant redistribution rights for project-derived tables.
5. Keep `unified_coverage/UNIFIED_COVERAGE_REPORT.md`, `DATA_DESCRIPTION.md`, `DATA_DICTIONARY.md`, `DATA_SOURCES.md` and `APPLY_TO_ANOTHER_CITY.md` in the release.
6. Run the following commands in a clean environment and retain their logs in the release QA record.

```powershell
python run_reproduction.py --check
python -m unittest discover -s tests -v
python unified_coverage/run.py --combine
```

7. Verify that `unified_coverage/results/ljubljana_maribor_by_group.csv`, both municipal `scene_audit.csv` files and the municipal figures exist. The comparison uses the unified 50% polygon rule. GAM, LightGBM and TreeSHAP remain explicitly identified as original Ljubljana model results.
8. Add a version, date, authors, ORCID values, abstract, keywords, funding statement, data-access statement and licence to the Zenodo record. Cite the resulting DOI in the manuscript and `CITATION.cff`.

The package must not imply that every input is openly redistributable. The Zenodo landing page should identify bundled files, omitted files, external download sources, licences and the exact command used for each result family.
