"""Pure numerical definitions: identical domains, exact ranks, disjoint memberships."""
import math
import numpy as np
from scipy.stats import rankdata, kendalltau

NAMES=['TA','EA','HF']
PAIRS=[(0,1),(0,2),(1,2)]
CLASSES={0:'None',1:'TA only',2:'EA only',3:'TA + EA only',4:'HF only',5:'TA + HF only',6:'EA + HF only',7:'All three',8:'Missing / insufficient support'}

def eligible(values,counts,total,support):
    return np.isfinite(values).all(axis=1)&(counts>=math.ceil(support*total))

def top(values,domain,fraction,ids):
    assert np.isfinite(values[domain]).all()
    pos=np.flatnonzero(domain);chosen=np.zeros(len(values),bool)
    k=math.ceil(round(fraction*len(pos),10))
    order=np.lexsort((np.asarray(ids).astype(str)[pos],-values[pos]))
    chosen[pos[order[:k]]]=True
    if not k:return chosen,dict(boundary=np.nan,boundary_tied=0,tied_selected=0,tied_excluded=0,strictly_above=0,selected=0)
    boundary=float(values[pos[order[k-1]]]);ties=domain&(values==boundary);above=domain&(values>boundary)
    return chosen,dict(boundary=boundary,boundary_tied=int(ties.sum()),tied_selected=int((ties&chosen).sum()),tied_excluded=int((ties&~chosen).sum()),strictly_above=int(above.sum()),selected=k)

def jaccard(a,b):
    union=int((a|b).sum());return float((a&b).sum()/union) if union else np.nan

def sets_and_classes(values,domain,fraction,ids):
    selected=[];boundaries=[]
    for i in range(3):
        a,b=top(values[:,i],domain,fraction,ids);selected.append(a);boundaries.append(b)
    selected=np.column_stack(selected);classes=selected@np.array([1,2,4],dtype=np.int8);classes[~domain]=8
    return selected,classes,boundaries

def statistics(selected,domain):
    n=int(domain.sum());members=selected.sum(axis=1);union=int((members>0).sum());all3=int((members==3).sum())
    d=dict(eligible_cells=n,selected_per_indicator=int(selected[:,0].sum()),union_cells=union,all_three_cells=all3,exactly_two_cells=int((members==2).sum()),exactly_one_cells=int((members==1).sum()),none_cells=int((domain&(members==0)).sum()),all_three_pct_domain=100*all3/n,all_three_pct_union=100*all3/union,exactly_one_pct_domain=100*(members==1).sum()/n,exactly_one_pct_union=100*(members==1).sum()/union,additional_to_TA_cells=int(((selected[:,1]|selected[:,2])&~selected[:,0]).sum()))
    d['additional_to_TA_pct_of_TA']=100*d['additional_to_TA_cells']/selected[:,0].sum();d['additional_to_TA_pct_domain']=100*d['additional_to_TA_cells']/n
    if len(set(selected.sum(axis=0)))!=1:d['selected_per_indicator']=np.nan
    for i,j in PAIRS:
        key=NAMES[i]+'_'+NAMES[j];inter=int((selected[:,i]&selected[:,j]).sum());un=int((selected[:,i]|selected[:,j]).sum())
        d['jaccard_'+key]=inter/un;d['intersection_'+key]=inter;d['union_'+key]=un;d['shared_fraction_'+key]=inter/selected[:,i].sum()
    return d

def percentile_ranks(values,domain):
    # Average tied ranks; empirical midpoint ranks 100*(rank-0.5)/N.
    ranks=np.full(values.shape,np.nan)
    for i in range(3):ranks[domain,i]=100*(rankdata(values[domain,i],method='average')-.5)/domain.sum()
    return ranks

def correlations(values,domain):
    ranks=percentile_ranks(values,domain);rows=[]
    for i,j in PAIRS:
        a,b=ranks[domain,i],ranks[domain,j]
        rho=float(np.corrcoef(a,b)[0,1]) if np.ptp(a)>0 and np.ptp(b)>0 else np.nan
        # Do not request or retain conventional cell-level significance tests.
        tau=float(kendalltau(values[domain,i],values[domain,j],variant='b',method='asymptotic').statistic)
        rows.append(dict(pair=NAMES[i]+'_'+NAMES[j],spearman=rho,kendall_tau_b=tau,eligible_cells=int(domain.sum())))
    return rows,ranks

def subset_indicators(anomaly,hot,indices,ta_float32=True):
    # Pandas temporal quantiles interpolate float32 observations in float64.
    # Promote BEFORE subtraction; otherwise float32 (upper-lower) loses precision.
    sub=np.asarray(anomaly[:,indices],dtype=float);n=np.isfinite(sub).sum(axis=1);ordered=np.sort(np.where(np.isfinite(sub),sub,np.inf),axis=1)
    def quantile(q):
        h=np.maximum(n-1,0)*q;lo=np.floor(h).astype(int);hi=np.ceil(h).astype(int);row=np.arange(len(n))
        a=ordered[row,lo];b=ordered[row,hi]
        with np.errstate(invalid='ignore'):v=a+(b-a)*(h-lo)
        v[n==0]=np.nan;return v
    ta=quantile(.5)
    if ta_float32:ta=ta.astype(np.float32).astype(float)
    ea=quantile(.9);h=np.nansum(hot[:,indices],axis=1);hf=np.divide(h,n,out=np.full(len(n),np.nan),where=n>0)
    return np.column_stack([ta,ea,hf]),n
