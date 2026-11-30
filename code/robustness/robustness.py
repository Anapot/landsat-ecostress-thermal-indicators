"""Manuscript §3.4: support/rank sensitivity and held-out-scene/year checks."""
import math

import numpy as np
import pandas as pd

from core import jaccard, top
from indicators import complementarity
from loyo import temporal_checks


def loso(ids, scenes, anomaly, hot, support=.5, fraction=.1):
    """Compare held-out inclusive spatial hotspots to exact-rank remaining HF."""
    valid = np.isfinite(hot)
    count, hits = valid.sum(axis=1), np.nansum(hot, axis=1)
    for i, scene in enumerate(scenes):
        remaining = count-valid[:,i]
        remaining_hits = hits-np.nan_to_num(hot[:,i])
        domain = valid[:,i] & (remaining >= math.ceil((len(scenes)-1)*support))
        if not domain.any():
            yield dict(scene_id=scene, eligible_cells=0, jaccard=np.nan)
            continue
        hf = np.divide(remaining_hits,remaining,out=np.zeros(len(ids)),where=remaining>0)
        ranked, _ = top(hf,domain,fraction,ids)
        single = domain & (hot[:,i] == 1)
        yield dict(scene_id=scene,eligible_cells=int(domain.sum()),single_cells=int(single.sum()),
                   recurrence_cells=int(ranked.sum()),both=int((single&ranked).sum()),jaccard=jaccard(single,ranked))


def loyo(ids, scene_ids, years, group, anomaly, hot):
    """Use the original training-defined classes and near-cutoff controls."""
    rows = []
    thresholds = np.nanquantile(anomaly,.9,axis=0)
    temporal_checks(group,ids,anomaly,hot,years,thresholds,rows)
    for row in rows:
        row["scene_id"] = scene_ids[row.pop("scene_index")]
    return pd.DataFrame(rows)


def scenarios(values, counts, total, ids, supports, ranks):
    for support in supports:
        for rank in ranks:
            summary, _ = complementarity(values, counts, total, ids, support, rank)
            yield dict(support_fraction=support,selection_fraction=rank,**summary)
