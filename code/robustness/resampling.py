"""Real scene subsets; full-group scene hotspot thresholds remain invariant."""
import numpy as np
import pandas as pd
from core import eligible,sets_and_classes,statistics,subset_indicators,NAMES,jaccard

def summarize(df,keys,metrics):
    records=[]
    for key,d in df.groupby(keys,sort=False):
        row=dict(zip(keys,key if isinstance(key,tuple) else [key]));row['repetitions']=len(d)
        for metric in metrics:
            x=d[metric]
            for label,p in [('p05',.05),('p25',.25),('median',.5),('p75',.75),('p95',.95)]:row[metric+'_'+label]=float(x.quantile(p))
            row[metric+'_iqr']=float(x.quantile(.75)-x.quantile(.25))
        records.append(row)
    return pd.DataFrame(records)

def resample(b):
    cfg=b.cfg;rows=[];members=[];frequencies=[]
    for gi,group in enumerate(cfg['groups']):
        c=b.cache[group];fullv=c['values'];fulle=eligible(fullv,c['n'],c['total'],.5)
        for size in cfg['sample_sizes']:
            if size>c['total']:continue
            rng=np.random.default_rng(np.random.SeedSequence([cfg['seed'],gi,size,7]));classcounts=np.zeros((len(b.ids),9),np.uint16);cached=None
            for rep in range(1,cfg['repetitions']+1):
                ix=np.sort(rng.choice(c['total'],size=size,replace=False))
                if cached is None or size!=c['total']:
                    v,n=subset_indicators(c['a'],c['hot'],ix);e=eligible(v,n,size,.5);sel,cl,_=sets_and_classes(v,e,.1,b.ids);row=statistics(sel,e)
                    common=e&fulle;subsel,subcl,_=sets_and_classes(v,common,.1,b.ids);fullsel,fullcl,_=sets_and_classes(fullv,common,.1,b.ids)
                    row.update(common_with_full_cells=int(common.sum()),class_agreement_common=float(np.mean(subcl[common]==fullcl[common])),high_union_class_agreement_common=float(np.mean(subcl[(subcl>0)&(subcl<8)|(fullcl>0)&(fullcl<8)]==fullcl[(subcl>0)&(subcl<8)|(fullcl>0)&(fullcl<8)])),subset_valid_min=int(n[e].min()),subset_valid_median=float(np.median(n[e])),subset_valid_max=int(n[e].max()))
                    for code in range(1,8):
                        union=((subcl==code)|(fullcl==code))&common
                        row['class_'+str(code)+'_jaccard_common']=jaccard(subcl==code,fullcl==code) if union.any() else np.nan
                        row['class_'+str(code)+'_pct_union']=100*np.sum(cl==code)/row['union_cells']
                    for k,name in enumerate(NAMES):row['selected_'+name+'_jaccard_full_common']=jaccard(subsel[:,k],fullsel[:,k])
                    added=(subsel[:,1]|subsel[:,2])&~subsel[:,0];fulladded=(fullsel[:,1]|fullsel[:,2])&~fullsel[:,0];row['additional_to_TA_jaccard_full_common']=jaccard(added,fulladded)
                    cached=(row.copy(),cl.copy())
                else:row,cl=cached[0].copy(),cached[1]
                row.update(model_key=group,n_sampled=size,n_full=c['total'],repetition=rep,experiment='full_group_no_sampling_variability' if size==c['total'] else 'scene_subset_without_replacement')
                rows.append(row);classcounts[np.arange(len(cl)),cl]+=1
                members.extend(dict(model_key=group,n_sampled=size,repetition=rep,scene_id=c['scene_ids'][i]) for i in ix)
                if rep%50==0:print(f'Scene subsets: {group}, {size}, {rep}/{cfg["repetitions"]}',flush=True)
            frame=pd.DataFrame(dict(grid_id=b.ids,model_key=group,n_sampled=size,eligible_repetitions=cfg['repetitions']-classcounts[:,8],all_repetitions=cfg['repetitions']))
            for code in range(8):frame['class_'+str(code)+'_frequency_all_repetitions']=classcounts[:,code]/cfg['repetitions']
            frequencies.append(frame)
    df=pd.DataFrame(rows);df.to_csv(b.out/'tables/06_sample_size_repetitions.csv',index=False)
    metrics=[c for c in df.columns if c not in ['model_key','n_sampled','n_full','repetition','experiment']]
    summary=summarize(df,['model_key','n_sampled','n_full','experiment'],metrics);summary.to_csv(b.out/'tables/06_sample_size_sensitivity.csv',index=False)
    pd.DataFrame(members).to_csv(b.out/'tables/06_sampled_scene_membership.csv',index=False)
    pd.concat(frequencies,ignore_index=True).to_parquet(b.out/'spatial_data/06_resampled_membership_frequencies.parquet',index=False)
    return summary
