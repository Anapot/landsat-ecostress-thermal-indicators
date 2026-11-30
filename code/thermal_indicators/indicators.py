"""Manuscript §§3.1–3.3: calculate indicators from screened scene–cell LST."""
import numpy as np
import pandas as pd

from core import eligible, sets_and_classes, statistics, subset_indicators


def scene_arrays(records, cell_ids, scene_ids, spatial_percentile=.90):
    """Return cell-by-scene anomalies and inclusive hotspot flags; NaN is missing."""
    required = {"grid_id", "scene_id", "lst_median_c", "valid"}
    if not required <= set(records):
        raise ValueError(f"Missing observation columns: {sorted(required-set(records))}")
    if records.duplicated(["grid_id", "scene_id"]).any():
        raise ValueError("Duplicate scene–cell key")
    if not set(records.grid_id) <= set(cell_ids) or not set(records.scene_id) <= set(scene_ids):
        raise ValueError("Observation identifiers are absent from the grid or scene inventory")
    if not records.valid.isin([True, False]).all():
        raise ValueError("valid must be a non-missing boolean column")
    valid = records.loc[records.valid & np.isfinite(records.lst_median_c)].copy()
    if set(valid.scene_id) != set(scene_ids):
        raise ValueError("At least one listed scene has no valid observations")
    temperature = valid.pivot(index="grid_id", columns="scene_id", values="lst_median_c")
    values = temperature.reindex(index=cell_ids, columns=scene_ids).to_numpy(dtype=np.float32)
    anomalies = values - np.nanmedian(values, axis=0)
    cutoffs = np.nanquantile(anomalies, spatial_percentile, axis=0)
    hot = np.where(np.isfinite(anomalies), anomalies >= cutoffs, np.nan)
    return anomalies, hot


def calculate(anomalies, hot, temporal_percentile=.90):
    """Return TA, EA, HF and valid observation counts in cell order."""
    values, counts = subset_indicators(anomalies, hot, np.arange(anomalies.shape[1]))
    if temporal_percentile != .90:
        enough = counts > 0
        values[enough, 1] = np.nanquantile(anomalies[enough].astype(float), temporal_percentile, axis=1)
    return values, counts


def classify(values, counts, scenes, ids, support=.5, fraction=.1):
    """Rank only cells with common support and encode TA/EA/HF as bits 1/2/4."""
    domain = eligible(values, counts, scenes, support)
    if not domain.any():
        raise ValueError("No cells meet the configured observation support")
    selected, classes, bounds = sets_and_classes(values, domain, fraction, ids)
    return domain, selected, classes, bounds


def complementarity(values, counts, scenes, ids, support=.5, fraction=.1):
    domain, selected, classes, bounds = classify(values, counts, scenes, ids, support, fraction)
    report = statistics(selected, domain)
    extras = classes == 2
    report["ea_only_cells"] = int(extras.sum())
    report["ea_margin_median_c"] = np.median(values[extras,1]-bounds[1]["boundary"]) if extras.any() else np.nan
    return report, classes
