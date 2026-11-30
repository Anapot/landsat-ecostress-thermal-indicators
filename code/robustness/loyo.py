"""Original held-out-year procedure for section 3.4."""
import math
import numpy as np
from core import eligible, sets_and_classes, subset_indicators
CLASSES={"EA only":2,"Shared core":7,"TA only":1}

def temporal_checks(group, ids, anomaly, hot, years, threshold, rows):
    for year in np.unique(years):
        train = np.flatnonzero(years != year)
        test = np.flatnonzero(years == year)
        if len(train) < 7:
            continue
        values, support = subset_indicators(anomaly, hot, train)
        domain = eligible(values, support, len(train), 0.5)
        _, classes, cutoffs = sets_and_classes(values, domain, 0.10, ids)
        # Matched near-boundary comparison in training EA, strictly outside the union.
        below = np.flatnonzero((classes == 0) & (values[:, 1] < cutoffs[1]["boundary"]))
        order = np.lexsort((ids[below], -values[below, 1]))
        near = np.zeros(len(ids), dtype=bool)
        near[below[order[:np.sum(classes == 2)]]] = True
        masks = {name: classes == value for name, value in CLASSES.items()}
        masks["Near EA cutoff, unselected"] = near
        for scene in test:
            per_scene = []
            for name, mask in masks.items():
                observed = mask & np.isfinite(anomaly[:, scene])
                v = anomaly[observed, scene]
                selected, valid = int(mask.sum()), len(v)
                per_scene.append(dict(
                    record_type="held_out_scene", model_key=group, held_out_year=int(year),
                    scene_index=int(scene), category=name, training_scenes=len(train),
                    held_out_year_scenes=len(test), training_eligible_cells=int(domain.sum()),
                    training_min_valid=math.ceil(len(train) / 2), selected_cells=selected,
                    valid_test_cells=valid, test_coverage=valid / selected if selected else np.nan,
                    held_out_spatial_p90_c=threshold[scene],
                    held_out_hot_cells=int(hot[observed, scene].sum()),
                    held_out_hot_fraction=float(hot[observed, scene].mean()) if valid else np.nan,
                    held_out_median_c=float(np.median(v)) if valid else np.nan,
                    held_out_p90_c=float(np.quantile(v, .9)) if valid else np.nan))
            comparator = per_scene[-1]
            for row in per_scene:
                if min(row["test_coverage"], comparator["test_coverage"]) >= .5:
                    row["hot_fraction_difference_vs_near_cutoff"] = (
                        row["held_out_hot_fraction"] - comparator["held_out_hot_fraction"])
                    row["p90_difference_vs_near_cutoff_c"] = (
                        row["held_out_p90_c"] - comparator["held_out_p90_c"])
            rows.extend(per_scene)


