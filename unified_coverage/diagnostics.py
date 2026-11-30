"""Revised hotspot sensitivity and acquisition-clock diagnostics."""
import math

import numpy as np
import pandas as pd

from core import jaccard, top
from robustness import loyo


def hotspot_sensitivity(ids, scenes, anomaly, supports):
    valid = np.isfinite(anomaly)
    counts = valid.sum(axis=1)
    for q in (.85,.9,.95):
        fraction = round(1-q, 8)
        hot = valid & (anomaly >= np.nanquantile(anomaly,q,axis=0))
        hits = hot.sum(axis=1)
        for i,scene in enumerate(scenes):
            remaining = counts-valid[:,i]
            hf = np.divide(hits-hot[:,i],remaining,out=np.zeros(len(ids)),where=remaining>0)
            for support in supports:
                domain = valid[:,i] & (remaining>=math.ceil((len(scenes)-1)*support))
                ranked_scene,_ = top(anomaly[:,i],domain,fraction,ids)
                for name,cutoff in (("matched",fraction),("fixed10",.1)):
                    ranked_hf,_ = top(hf,domain,cutoff,ids)
                    for definition,single in (("original_full_threshold",domain & hot[:,i]),
                                               ("eligible_ranked",ranked_scene)):
                        yield dict(scene_id=scene,quantile=q,support_fraction=support,hf_definition=name,
                                   scene_definition=definition,eligible_cells=int(domain.sum()),
                                   single_cells=int(single.sum()),recurrence_cells=int(ranked_hf.sum()),
                                   both=int((single&ranked_hf).sum()),jaccard=jaccard(single,ranked_hf))


def clock_folds(ids,index,group,a,hot):
    windows={"ecostress_morning":[(7,9),(9,12)],"ecostress_afternoon":[(12,15),(15,18)]}
    hours=index.local_time.str[11:13].astype(int).to_numpy()
    for start,end in windows.get(group,[]):
        subset=(hours>=start)&(hours<end)
        chosen=index.loc[subset]
        if len(chosen)<8 or chosen.year.nunique()<2:
            continue
        rows=loyo(ids,chosen.scene_id.to_numpy(dtype=str),chosen.year.to_numpy(),group,a[:,subset],hot[:,subset])
        if not rows.empty:
            yield rows.assign(clock_band=f"{start:02}:00-{end:02}:00",total_scenes=len(chosen))


def keep_ea_only(ids,values,counts,total,baseline,scenarios):
    from indicators import classify
    initial=baseline==2
    for support,fraction in scenarios:
        _,_,classes,_=classify(values,counts,total,ids,support,fraction)
        common=int((initial&(classes==2)).sum())
        yield dict(support_fraction=support,selection_fraction=fraction,
                   baseline_ea_only=int(initial.sum()),retained_cells=common,
                   retained_pct=100*common/initial.sum() if initial.any() else np.nan)
