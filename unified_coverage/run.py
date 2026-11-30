"""Reproduce revised thermal indicators using the audited municipal inventories."""
import argparse
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd

from municipal_area import MINIMUM_COVERAGE, POLICY, coverage_fraction

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
RESULTS = HERE/"results"
LEGACY_MB = HERE/"inputs/legacy_maribor"
for folder in ("thermal_indicators","robustness","transect","figures"):
    sys.path.insert(0,str(PACKAGE/"code"/folder))
from core import correlations, jaccard, top
from indicators import calculate, classify, complementarity, scene_arrays
from resampling import resample
from robustness import loso, loyo, scenarios
from verify_transect import weighted_median
from diagnostics import clock_folds, hotspot_sensitivity, keep_ea_only


def inputs_for(city):
    out = RESULTS/city
    policy=json.loads((out/"coverage_policy.json").read_text(encoding="utf-8"))
    if policy != POLICY:
        raise ValueError(f"{city}: unexpected coverage policy")
    identifiers={"scene_id":str,"native_scene":str}
    inv = pd.read_csv(out/"scene_inventory.csv",dtype=identifiers)
    audit = pd.read_csv(out/"scene_audit.csv",dtype=identifiers)
    expected = audit.loc[audit.status.eq("included")]
    pd.testing.assert_frame_equal(inv.reset_index(drop=True),expected.reset_index(drop=True))
    if not inv.scene_id.is_unique or not inv.overpass_id.is_unique or inv.overpass_id.isna().any():
        raise ValueError(f"{city}: inventory requires one identified record per overpass")
    recalculated = np.array([coverage_fraction(v,t) for v,t in zip(inv.valid_area_m2,inv.municipal_area_m2)])
    if (recalculated < MINIMUM_COVERAGE).any() or not np.allclose(recalculated,inv.coverage_fraction,rtol=0,atol=1e-12):
        raise ValueError(f"{city}: inventory fails the municipal-area coverage check")
    grid = gpd.read_file(out/"grid.gpkg")
    observations = pd.read_parquet(out/"scene_cells.parquet")
    if set(observations.scene_id) != set(inv.scene_id) or not grid.cell_id.is_unique or grid.crs.to_epsg()!=3794:
        raise ValueError(f"{city}: grid or observations do not match inventory")
    return out, inv, audit, grid, observations


def analyse(city, cfg, full):
    out, inv, audit, grid, observations = inputs_for(city)
    ids = grid.cell_id.sort_values().to_numpy(dtype=str)
    baseline, cells, held_out, temporal, sensitivity, rho, cache = [], [], [], [], [], [], {}
    hotspot, clocks, retention = [], [], []
    for group in cfg["resampling"]["groups"]:
        index = inv.loc[inv.model_key.eq(group)].sort_values(["utc_time","scene_id"])
        scenes = index.scene_id.to_numpy(dtype=str)
        total = len(scenes)
        if not total:
            print(city,group,"no eligible observations",flush=True)
            continue
        print(city,group,total,flush=True)
        a, hot = scene_arrays(observations.loc[observations.scene_id.isin(scenes)],
                              ids,scenes,cfg["spatial_percentile"])
        if group=="landsat_morning" and city=="Ljubljana":
            representative_scene(out,ids,scenes,a,hot)
        values,n = calculate(a,hot,cfg["temporal_percentile"])
        summary,classes = complementarity(values,n,total,ids,cfg["support"],cfg["rank_fraction"])
        _,bounds=top(values[:,1],classes!=8,cfg["rank_fraction"],ids)
        margins=values[classes==2,1]-bounds["boundary"]
        summary.update(ea_cutoff_c=bounds["boundary"],ea_only_at_cutoff=int((margins==0).sum()),
                       ea_only_within_0_1c=int((margins<=.1).sum()))
        for label,quantile in (("p25",.25),("p75",.75),("max",1)):
            summary[f"ea_margin_{label}_c"]=float(np.quantile(margins,quantile)) if margins.size else np.nan
        baseline.append(dict(model_key=group,scenes=total,**summary))
        cells.append(pd.DataFrame(dict(model_key=group,grid_id=ids,TA_c=values[:,0],EA_c=values[:,1],
                                       HF=values[:,2],valid_observations=n,membership_code=classes)))
        domain = classes!=8
        rho.extend(dict(model_key=group,**row) for row in correlations(values,domain)[0])
        if total>=2:
            held_out.append(pd.DataFrame(loso(ids,scenes,a,hot)).assign(model_key=group))
            hotspot.append(pd.DataFrame(hotspot_sensitivity(ids,scenes,a,cfg["support_sensitivity"])).assign(model_key=group))
        if index.year.nunique()>1 and total>=8:
            fold = loyo(ids,scenes,index.year.to_numpy(),group,a,hot)
            if not fold.empty:
                temporal.append(fold)
            clocks.extend(clock_folds(ids,index,group,a,hot))
        sensitivity.extend(dict(model_key=group,**row) for row in scenarios(
            values,n,total,ids,cfg["support_sensitivity"],cfg["rank_sensitivity"]))
        retention.extend(dict(model_key=group,**row) for row in keep_ea_only(
            ids,values,n,total,classes,[(s,r) for s in cfg["support_sensitivity"] for r in cfg["rank_sensitivity"]]))
        cache[group]=dict(values=values,n=n,total=total,a=a,hot=hot,scene_ids=scenes)
    baseline = pd.DataFrame(baseline)
    baseline["ea_only_pct_ea"]=100*baseline.ea_only_cells/baseline.selected_per_indicator
    baseline.to_csv(out/"indicator_complementarity.csv",index=False)
    frame = pd.concat(cells,ignore_index=True)
    frame.to_parquet(out/"indicator_cell_membership.parquet",index=False)
    pd.DataFrame(rho).to_csv(out/"spatial_rank_agreement.csv",index=False)
    pd.DataFrame(sensitivity).to_csv(out/"support_and_rank_sensitivity.csv",index=False)
    pd.DataFrame(retention).to_csv(out/"ea_only_threshold_retention.csv",index=False)
    loso_frame=pd.concat(held_out,ignore_index=True)
    loso_frame.to_csv(out/"loso.csv",index=False)
    hotspot_frame=pd.concat(hotspot,ignore_index=True)
    primary=hotspot_frame.query("quantile == .9 and support_fraction == .5 and hf_definition == 'matched' and scene_definition == 'original_full_threshold'")
    np.testing.assert_allclose(loso_frame.jaccard,primary.jaccard,rtol=0,atol=1e-12)
    hotspot_frame.to_csv(out/"loso_threshold_sensitivity.csv",index=False)
    hotspot_frame.groupby(["model_key","quantile","support_fraction","hf_definition","scene_definition"]).jaccard.agg(
        jaccard_median="median",jaccard_p25=lambda v:v.quantile(.25),jaccard_p75=lambda v:v.quantile(.75)
    ).to_csv(out/"loso_threshold_summary.csv")
    folds=pd.concat(temporal,ignore_index=True)
    folds.to_csv(out/"loyo_scenes.csv",index=False)
    annual=folds.dropna(subset=["p90_difference_vs_near_cutoff_c"]).groupby(
        ["model_key","held_out_year","category"],as_index=False).agg(
            comparable_scenes=("scene_id","size"),contrast_c=("p90_difference_vs_near_cutoff_c","median"))
    annual["positive"]=annual.contrast_c.gt(0)
    annual.to_csv(out/"loyo_annual.csv",index=False)
    if clocks:
        clock=pd.concat(clocks,ignore_index=True)
        clock.to_csv(out/"loyo_clock_band_scenes.csv",index=False)
        clock.query("category == 'EA only'").dropna(subset=["p90_difference_vs_near_cutoff_c"]).groupby(
            ["model_key","clock_band","total_scenes","held_out_year"],as_index=False).agg(
                comparable_scenes=("scene_id","size"),contrast_c=("p90_difference_vs_near_cutoff_c","median")
            ).assign(positive=lambda d:d.contrast_c.gt(0)).to_csv(out/"loyo_clock_band_annual.csv",index=False)
    overview=annual.loc[annual.category.eq("EA only")].groupby("model_key").positive.agg(
        loyo_positive_years="sum",loyo_comparable_years="size")
    if full:
        for folder in ("tables","spatial_data"):
            (out/folder).mkdir(exist_ok=True)
        settings=dict(cfg["resampling"])
        settings["groups"]=[g for g in settings["groups"] if g in cache]
        draws=resample(SimpleNamespace(cfg=settings,cache=cache,ids=ids,out=out))
    else:
        draws=pd.read_csv(out/"tables/06_sample_size_sensitivity.csv") if (out/"tables/06_sample_size_sensitivity.csv").is_file() else pd.DataFrame()
    baseline=baseline.join(overview,on="model_key").join(
        loso_frame.groupby("model_key").jaccard.median().rename("loso_jaccard_median"),on="model_key")
    if not draws.empty:
        baseline=baseline.merge(draws.loc[draws.n_sampled.eq(13),
            ["model_key","experiment","class_2_jaccard_common_p05","class_2_jaccard_common_median","class_2_jaccard_common_p95"]],
            on="model_key",how="left",validate="1:1")
    inv.groupby(["model_key","year"]).size().unstack(fill_value=0).to_csv(out/"scene_counts_by_year.csv")
    previous = PACKAGE/"data/01_satellite_observations/scene_inventory.csv" if city=="Ljubljana" else LEGACY_MB/"scene_inventory.csv"
    previous = pd.read_csv(previous,dtype={"scene_id":str})
    rectangle=set(previous.loc[previous.model_key.str.startswith("ecostress"),"scene_id"]) if city=="Ljubljana" else set()
    audit["previously_included"] = audit.scene_id.isin(previous.scene_id)
    audit["previous_screen"] = np.where(audit.scene_id.isin(rectangle),"rectangle",
                                        np.where(audit.previously_included,"polygon_pixel_count",""))
    if city=="Ljubljana":
        history=pd.read_csv(HERE/"inputs/legacy_ljubljana_ecostress_coverage.csv")[
            ["scene_id","old_valid_share_aoi","new_valid_share_aoi"]].rename(columns={
                "old_valid_share_aoi":"historical_rectangular_fraction",
                "new_valid_share_aoi":"historical_polygon_pixel_fraction"})
    else:
        history=pd.read_csv(LEGACY_MB/"rectangular_trial.csv").query(
            "model_key != 'landsat_morning'")[["scene_id","screening_fraction","coverage_fraction"]].rename(columns={
                "screening_fraction":"historical_rectangular_trial_fraction",
                "coverage_fraction":"historical_polygon_pixel_fraction"})
    audit=audit.merge(history,on="scene_id",how="left",validate="1:1")
    audit.to_csv(out/"inventory_lineage.csv",index=False)
    for version, table in (("original",previous),("revised",inv)):
        table=table.copy()
        table["sensor"]=np.where(table.model_key.eq("landsat_morning"),
                                 table.scene_id.str[:4],"ECOSTRESS")
        if "coverage_fraction" not in table:
            table["coverage_fraction"]=table.polygon_valid_fraction
        table.groupby("sensor").coverage_fraction.agg(
            scenes="size",min_polygon_coverage="min",median_polygon_coverage="median",
            max_polygon_coverage="max").to_csv(out/f"coverage_summary_{version}.csv")
    missing=set(previous.scene_id)-set(audit.scene_id)
    if missing:
        raise ValueError(f"Historical scene records missing from audit: {sorted(missing)}")
    if city=="Ljubljana":
        transect(out,frame)
        previous_spatial(out,frame)
        figure4=PACKAGE/"data/08_figure_data/figure4"
        retained=pd.concat([pd.read_csv(figure4/f"figure4c_{name}_sensitivity.csv")
                            for name in ("support","selection")])
        keys=["model_key","support_fraction","selection_fraction"]
        retained[keys+["retained_pct"]].merge(pd.DataFrame(retention)[keys+["retained_pct"]],
            on=keys,suffixes=("_original","_revised"),validate="1:1").assign(
                difference=lambda d:d.retained_pct_revised-d.retained_pct_original
            ).to_csv(out/"historical_ea_only_retention_changes.csv",index=False)
    city_summary=baseline.assign(city=city)
    city_summary.to_csv(out/"city_summary.csv",index=False)
    return city_summary


def representative_scene(out,ids,scenes,a,hot):
    archived=pd.read_parquet(PACKAGE/"data/04_hotspot_comparison/representative_scene_maps.parquet",
                             columns=["scene_id"]).scene_id.iloc[0]
    found=np.flatnonzero(scenes==archived)
    if not len(found):
        (out/"representative_scene_excluded.txt").write_text(archived,encoding="utf-8")
        return
    i=found.item()
    remaining=np.delete(hot,i,axis=1)
    n=np.isfinite(remaining).sum(axis=1)
    hf=np.divide(np.nansum(remaining,axis=1),n,out=np.full(len(n),np.nan),where=n>0)
    domain=np.isfinite(a[:,i]) & (n>=int(np.ceil(.5*remaining.shape[1])))
    selected,_=top(hf,domain,.1,ids)
    single=hot[:,i]==1
    codes=(single.astype(np.int8)+2*selected).astype(np.int8)
    codes[~domain]=4
    result=pd.DataFrame(dict(grid_id=ids,scene_id=archived,scene_hot=hot[:,i],loo_hf=hf,
                             loo_n=n,eligible=domain,recurrent_selected=selected,agreement_class=codes))
    result.to_parquet(out/"representative_scene.parquet",index=False)


def transect(out, cells):
    old_grid=gpd.read_file(PACKAGE/"local_only/grid_100m_mol.gpkg").set_index("cell_id")
    lower=old_grid.bounds[["minx","miny"]].div(100).round().astype(int)
    lookup=(lower.minx.astype(str)+"_"+lower.miny.astype(str)).rename("grid_id_revised")
    old=pd.read_csv(PACKAGE/"data/07_transect/transect_profile_values.csv")
    profile=old.join(lookup,on="grid_id").merge(
        cells.rename(columns={"grid_id":"grid_id_revised"}),on=["model_key","grid_id_revised"],
        how="left",suffixes=("_original",""),validate="1:1")
    profile.to_csv(out/"transect_profile.csv",index=False)
    rows=[]
    for (group,zone),part in profile.groupby(["model_key","zone"]):
        supported=part.dropna(subset=["TA_c","EA_c","HF"])
        w=supported.intersection_length_m.to_numpy()
        rows.append(dict(model_key=group,zone=zone,covered_length_m=w.sum(),
                         TA_mean_c=np.average(supported.TA_c,weights=w),
                         EA_weighted_median_c=weighted_median(supported.EA_c.to_numpy(),w),
                         HF_mean=np.average(supported.HF,weights=w)))
    table=pd.DataFrame(rows).set_index(["model_key","zone"])
    table.to_csv(out/"transect_sections.csv")
    contrast=table.xs("impervious",level="zone")-table.xs("park",level="zone")
    contrast.to_csv(out/"transect_contrasts.csv")
    old=pd.read_csv(PACKAGE/"data/07_transect/segment_comparison.csv").set_index(["model_key","zone"])
    cols=["TA_mean_c","EA_weighted_median_c","HF_mean"]
    original=old.xs("impervious",level="zone")[cols]-old.xs("park",level="zone")[cols]
    original.stack().rename("original").to_frame().join(contrast[cols].stack().rename("revised")).assign(
        difference=lambda d:d.revised-d.original).rename_axis(["model_key","metric"]).to_csv(out/"transect_contrast_changes.csv")


def previous_spatial(out,cells):
    old=pd.read_csv(PACKAGE/"data/03_thermal_indicators/cell_indicators.csv")
    fields=["TA_c","EA_c","HF"]
    old=old.rename(columns=dict(zip(["median_scene_anomaly_c","p90_scene_anomaly_c","hot_frequency"],fields)))
    rows=[]
    for group,part in old.groupby("model_key"):
        values=part[fields].to_numpy()
        _,_,codes,_=classify(values,part.valid_scene_count.fillna(0).to_numpy(),
                             part.total_scene_count.max(),part.grid_id.to_numpy(),.5,.1)
        archived=part.assign(grid_id=part.grid_id.str.removeprefix("SIHM100_"),membership_code=codes)
        joined=archived[["grid_id","membership_code",*fields]].merge(
            cells.loc[cells.model_key.eq(group)],on="grid_id",suffixes=("_original","_revised"),validate="1:1")
        support=joined.query("membership_code_original != 8 and membership_code_revised != 8")
        for field,bit in zip(fields,[1,2,4]):
            a=support[field+"_original"]
            b=support[field+"_revised"]
            rows.append(dict(model_key=group,indicator=field,common_eligible_cells=len(support),
                             pearson=a.corr(b),spearman=a.corr(b,method="spearman"),
                             median_absolute_change=(b-a).abs().median(),
                             top_decile_jaccard=jaccard((support.membership_code_original&bit)!=0,
                                                        (support.membership_code_revised&bit)!=0)))
        rows.append(dict(model_key=group,indicator="EA_only",common_eligible_cells=len(support),
                         top_decile_jaccard=jaccard(support.membership_code_original==2,
                                                   support.membership_code_revised==2)))
    pd.DataFrame(rows).to_csv(out/"historical_spatial_changes.csv",index=False)


def comparison(result):
    result.to_csv(RESULTS/"ljubljana_maribor.csv",index=False)
    summary_fields=["scenes","jaccard_TA_EA","jaccard_TA_HF","jaccard_EA_HF","all_three_pct_union",
                    "additional_to_TA_pct_of_TA","ea_only_cells","ea_only_pct_ea","loyo_positive_years",
                    "loyo_comparable_years","loso_jaccard_median","class_2_jaccard_common_median"]
    wide=result.pivot(index="model_key",columns="city",values=[field for field in summary_fields if field in result])
    wide.columns=[f"{field}_{city}" for field,city in wide.columns]
    wide.to_csv(RESULTS/"ljubljana_maribor_by_group.csv")
    overlap=[]
    inventories={city:pd.read_csv(RESULTS/city/"scene_inventory.csv") for city in ("Ljubljana","Maribor")}
    for group in wide.index:
        left,right=(set(inv.loc[inv.model_key.eq(group),"overpass_id"]) for inv in inventories.values())
        overlap.append(dict(model_key=group,ljubljana=len(left),maribor=len(right),shared=len(left&right),
                            ljubljana_only=len(left-right),maribor_only=len(right-left)))
    pd.DataFrame(overlap).to_csv(RESULTS/"cross_city_overpass_overlap.csv",index=False)
    fields=["scenes","eligible_cells","selected_per_indicator","union_cells","all_three_cells",
            "all_three_pct_union","jaccard_TA_EA","jaccard_TA_HF","jaccard_EA_HF",
            "additional_to_TA_cells","additional_to_TA_pct_of_TA","ea_only_cells","ea_only_pct_ea",
            "ea_cutoff_c","ea_margin_p25_c","ea_margin_median_c","ea_margin_p75_c","ea_margin_max_c",
            "ea_only_at_cutoff","ea_only_within_0_1c","loyo_positive_years","loyo_comparable_years","loso_jaccard_median",
            "class_2_jaccard_common_median"]
    old_lj=pd.read_csv(PACKAGE/"data/03_thermal_indicators/indicator_complementarity_final.csv")
    old_lj_year=pd.read_csv(PACKAGE/"data/08_figure_data/figure4/figure4a_loyo.csv")
    old_lj=old_lj.join(old_lj_year.groupby("model_key").positive_contrast.agg(
        loyo_positive_years="sum",loyo_comparable_years="size"),on="model_key")
    old_lj_sample=pd.read_csv(PACKAGE/"data/08_figure_data/figure4/figure4b_resampling.csv")
    old_lj=old_lj.join(old_lj_sample.loc[old_lj_sample.n_sampled.eq(13)].set_index("model_key")[
        "class_2_jaccard_common_median"],on="model_key")
    old_loso=pd.read_csv(PACKAGE/"data/04_hotspot_comparison/loocv_agreement_metrics.csv").query(
        "quantile == .9 and support_fraction == .5 and hf_definition == 'matched' and scene_definition == 'original_full_threshold'")
    old_lj=old_lj.join(old_loso.groupby("model_key").jaccard.median().rename("loso_jaccard_median"),on="model_key")
    old_mb_path=LEGACY_MB
    old_mb=pd.read_csv(old_mb_path/"indicator_complementarity.csv")
    old_mb_compare=pd.read_csv(old_mb_path/"city_comparison.csv").query("city == 'Maribor'").set_index("model_key")
    old_mb=old_mb.join(old_mb_compare[["ea_only_pct_ea","loyo_positive_years","loyo_comparable_years",
                                     "ea_only_jaccard_median"]].rename(columns={
                                         "ea_only_jaccard_median":"class_2_jaccard_common_median"}),on="model_key")
    old_mb=old_mb.join(pd.read_csv(old_mb_path/"loso.csv").groupby("model_key").jaccard.median().rename(
        "loso_jaccard_median"),on="model_key")
    old=pd.concat([old_lj.assign(city="Ljubljana"),old_mb.assign(city="Maribor")])
    keys=["city","model_key"]
    revised=result.reindex(columns=keys+fields).melt(id_vars=keys,var_name="metric",value_name="revised")
    original=old.reindex(columns=keys+fields).melt(id_vars=keys,var_name="metric",value_name="original")
    changes=original.merge(revised,on=keys+["metric"],validate="1:1")
    changes["difference"]=changes.revised-changes.original
    changes["comparison_note"]=""
    identical_draws=changes.city.eq("Ljubljana") & changes.model_key.eq("ecostress_night") & changes.metric.eq(
        "class_2_jaccard_common_median")
    changes.loc[identical_draws,"comparison_note"]="Historical 13-scene sample equalled the full group"
    changes.to_csv(RESULTS/"historical_numeric_changes.csv",index=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",action="store_true",help="Include the original 200-draw resampling design")
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--city",choices=("Ljubljana","Maribor"))
    mode.add_argument("--combine",action="store_true",help="Combine completed municipal analyses")
    args=parser.parse_args()
    cfg=json.loads((PACKAGE/"config/ljubljana.json").read_text(encoding="utf-8"))
    cities=("Ljubljana","Maribor")
    if args.city:
        analyse(args.city,cfg,args.all)
    elif args.combine:
        comparison(pd.concat([pd.read_csv(RESULTS/city/"city_summary.csv") for city in cities],ignore_index=True))
    else:
        if not all((RESULTS/city/"coverage_policy.json").is_file() for city in cities):
            parser.exit(2,"Revised municipal inputs require completed preparation for both cities.\n")
        comparison(pd.concat([analyse(city,cfg,args.all) for city in cities],ignore_index=True))


if __name__=="__main__":
    main()
