"""Manuscript §3.6: verify route lengths and original section statistics."""
import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.ops import substring


def weighted_median(values, weights):
    order = np.argsort(values,kind="stable")
    cumulative = np.cumsum(weights[order])
    return values[order[np.searchsorted(cumulative,cumulative[-1]*.5,side="left")]]


def evaluate(package, indicator_cells, output):
    profile = pd.read_csv(package/"data/07_transect/transect_profile_values.csv")
    geometry = gpd.read_file(package/"local_only/transects.gpkg",layer="candidates")
    line = geometry.loc[geometry.candidate_id.eq("candidate_1")].geometry.item()
    grid = gpd.read_file(package/"local_only/grid_100m_mol.gpkg").set_index("cell_id")
    assert grid.crs.to_epsg()==geometry.crs.to_epsg()==3794 and round(line.length)==3413
    assert profile.grid_id.nunique()==48
    route = pd.read_csv(package/"data/07_transect/candidate_selection.csv").query("candidate_id == 'candidate_1'").iloc[0]
    edges=[0,route.park_end_m,route.impervious_start_m,line.length]
    for (zone, part), (start,end) in zip(profile.groupby("zone",sort=False),zip(edges,edges[1:])):
        segment=substring(line,start,end)
        for row in part.drop_duplicates("grid_id").itertuples():
            length=grid.loc[row.grid_id].geometry.intersection(segment).length
            np.testing.assert_allclose(length,row.intersection_length_m,rtol=0,atol=1e-7)
    keys=["model_key","grid_id"]
    matched=profile.merge(indicator_cells,on=keys,suffixes=("_archived","_computed"),validate="1:1")
    assert len(matched)==len(profile)
    for col in ("TA_c","EA_c","HF"):
        np.testing.assert_allclose(matched[col+"_archived"],matched[col+"_computed"],atol=1e-5,rtol=0)
    stats=[]
    for (group,zone), p in profile.groupby(["model_key","zone"],sort=False):
        w=p.intersection_length_m.to_numpy()
        stats.append(dict(model_key=group,zone=zone,TA_mean_c=np.average(p.TA_c,weights=w),
            EA_weighted_median_c=weighted_median(p.EA_c.to_numpy(),w),HF_mean=np.average(p.HF,weights=w)))
    result=pd.DataFrame(stats).set_index(["model_key","zone"])
    reference=pd.read_csv(package/"data/07_transect/segment_comparison.csv").set_index(["model_key","zone"])
    np.testing.assert_allclose(result,reference.loc[result.index,result.columns],atol=1e-10,rtol=0)
    result.to_csv(output/"transect_sections.csv")
    (result.xs("impervious",level="zone")-result.xs("park",level="zone")).to_csv(output/"transect_contrasts.csv")
