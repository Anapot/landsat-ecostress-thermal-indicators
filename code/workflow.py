"""Package-local data access, validation and analysis dispatch."""
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pyproj import CRS

from indicators import scene_arrays, calculate, complementarity
from robustness import loso, loyo, scenarios
from verify_models import evaluate as verify_models
from verify_transect import evaluate as verify_transect


def resolve(base,value):
    path=Path(value)
    if path.is_absolute() or not (base/path).resolve().is_relative_to(base.resolve()):
        raise ValueError(f"Path must be relative to its input directory: {value}")
    return base/path


def grid_info(base,cfg):
    grid=gpd.read_file(resolve(base,cfg["grid"]))
    area=gpd.read_file(resolve(base,cfg["boundary"]))
    if grid.crs!=CRS.from_user_input(cfg["crs"]) or not grid.crs.is_projected:
        raise ValueError("Grid CRS must match the configured projected CRS")
    if area.crs is None or area.empty or not grid.cell_id.is_unique or grid.cell_id.isna().any():
        raise ValueError("Invalid boundary or non-unique grid identifiers")
    if grid.empty or grid.geometry.is_empty.any() or not grid.geometry.is_valid.all():
        raise ValueError("Invalid grid geometries")
    if grid.crs.axis_info[0].unit_conversion_factor!=1:
        raise ValueError("Grid CRS must use metres")
    extent=grid.geometry.bounds
    resolution=cfg["grid_resolution_m"]
    np.testing.assert_allclose(extent.maxx-extent.minx,resolution,atol=1e-6,rtol=0)
    np.testing.assert_allclose(extent.maxy-extent.miny,resolution,atol=1e-6,rtol=0)
    origin=extent[["minx","miny"]].min()
    lattice=(extent[["minx","miny"]]-origin)/resolution
    np.testing.assert_allclose(lattice,np.round(lattice),atol=1e-7,rtol=0)
    centroid=grid.geometry.centroid
    outside=int((~grid.geometry.intersects(area.to_crs(grid.crs).geometry.union_all())).sum())
    if outside!=cfg.get("archived_cells_outside_boundary",0):
        raise ValueError(f"Unexpected cells outside the study polygon: {outside}")
    return grid,centroid,origin


def check(root,cfg):
    manifest=root/"metadata/file_manifest.csv"
    if manifest.exists():
        with manifest.open(encoding="utf-8",newline="") as stream:
            for row in csv.DictReader(stream):
                path=resolve(root,row["path"])
                with path.open("rb") as file:
                    if path.stat().st_size!=int(row["bytes"]) or hashlib.file_digest(file,"sha256").hexdigest()!=row["sha256"]:
                        raise ValueError(f"Manifest verification failed for {row['path']}")
    else:
        raise FileNotFoundError(manifest)
    for path in (root/"code").rglob("*.py"):
        if "D:\\apotocni" in path.read_text(encoding="utf-8"):
            raise ValueError(f"Author-specific project path in {path.name}")
    grid,_,origin=grid_info(root,cfg)
    inv=pd.read_csv(resolve(root,cfg["observation_inventory"]))
    if not inv.scene_id.is_unique or inv.groupby("model_key").size().to_dict()!=cfg["groups"]:
        raise ValueError("Unexpected Ljubljana inventory counts or duplicate scene IDs")
    assert inv.sensor.value_counts().to_dict()=={"ECOSTRESS":112,"Landsat 8":44,"Landsat 9":18}
    assert inv.year.between(2018,2025).all()
    for row in inv.itertuples():
        local_time=datetime.strptime(row.local_time,"%H:%M:%S")
        hour=local_time.hour
        expected=("morning" if 7<=hour<12 else "afternoon" if 12<=hour<18
                  else "evening" if 18<=hour<22 else "night")
        prefix="landsat" if row.sensor_family=="Landsat" else "ecostress"
        assert row.model_key==f"{prefix}_{expected}"
        if prefix=="ecostress":
            utc=datetime.strptime(row.scene_id,"%Y%m%dT%H%M%S").replace(tzinfo=timezone.utc)
        else:
            utc=datetime.fromisoformat(f"{row.acquisition_date}T{row.utc_time}+00:00")
        local=utc.astimezone(ZoneInfo(cfg["timezone"]))
        assert utc.date().isoformat()==row.acquisition_date and local.strftime("%H:%M:%S")==row.local_time
        assert local.date().isoformat()==row.local_acquisition_date
    assert cfg["spatial_cv"]==dict(folds=5,block_m=1000,buffer_m=300)
    assert cfg["resampling"]["seed"]==20261108 and cfg["resampling"]["repetitions"]==200
    for group in cfg["groups"]:
        path=resolve(root,cfg["observation_directory"])/f"{group}.parquet"
        cols=set(pq.read_schema(path).names)
        if not {"grid_id","scene_id","lst_median_c","lst_mean_c","valid_pixel_share","valid"}<=cols:
            raise ValueError(f"Invalid dataset schema: {path.name}")
        keys=pd.read_parquet(path,columns=["grid_id","scene_id"])
        assert not keys.duplicated().any()
        assert set(keys.grid_id)<=set(grid.cell_id) and set(keys.scene_id)==set(inv.loc[inv.model_key.eq(group),"scene_id"])
    print(f"Verified package SHA-256, {len(inv)} scene records and {len(grid)} aligned cells; origin {tuple(origin)}.")
    print("Local-only package. Redistribution decisions remain open; see THIRD_PARTY_LICENSES.md.")
    return inv,grid


def indicator_work(root,cfg,inv,grid,out,robust=False,full=False):
    ids=grid.cell_id.sort_values().to_numpy(dtype=str)
    reference=pd.read_csv(root/"data/03_thermal_indicators/cell_indicators.csv")
    overlap=pd.read_csv(root/"data/03_thermal_indicators/indicator_complementarity_final.csv").set_index("model_key")
    expected_loso=pd.read_csv(root/"data/04_hotspot_comparison/loocv_agreement_metrics.csv")
    expected_loso=expected_loso.query("quantile == .9 and support_fraction == .5 and hf_definition == 'matched' and scene_definition == 'original_full_threshold'")
    expected_loyo=pd.read_csv(root/"data/08_figure_data/figure4/figure4a_loyo.csv")
    rows, cells, held_out, annual_rows, sensitivity, cache = [],[],[],[],[],{}
    for group,total in cfg["groups"].items():
        index=inv.loc[inv.model_key.eq(group)].set_index("scene_id")
        order=pd.read_csv(root/"metadata/scene_column_order.csv").query("model_key == @group")
        scenes=order.scene_id.to_numpy(dtype=str)
        assert set(scenes)==set(index.index) and len(scenes)==total
        print(f"§§3.2–3.4 {group}: {total} scenes from screened cell observations")
        observations=pd.read_parquet(resolve(root,cfg["observation_directory"])/f"{group}.parquet")
        a,hot=scene_arrays(observations,ids,scenes,cfg["spatial_percentile"])
        values,n=calculate(a,hot,cfg["temporal_percentile"])
        ref=reference.loc[reference.model_key.eq(group)].set_index("grid_id").reindex(ids)
        columns=["median_scene_anomaly_c","p90_scene_anomaly_c","hot_frequency"]
        np.testing.assert_allclose(values,ref[columns],atol=1e-5,rtol=0)
        np.testing.assert_array_equal(n,ref.valid_scene_count.fillna(0))
        summary,classes=complementarity(values,n,total,ids,cfg["support"],cfg["rank_fraction"])
        for name in ("eligible_cells","jaccard_TA_EA","jaccard_TA_HF","jaccard_EA_HF","additional_to_TA_cells","additional_to_TA_pct_of_TA","ea_only_cells","ea_margin_median_c"):
            np.testing.assert_allclose(summary[name],overlap.loc[group,name],atol=1e-6,rtol=0,err_msg=f"{group}/{name}")
        rows.append(dict(model_key=group,**summary))
        cells.append(pd.DataFrame(dict(model_key=group,grid_id=ids,TA_c=values[:,0],EA_c=values[:,1],
                                       HF=values[:,2],valid_observations=n,membership_code=classes)))
        if robust:
            scene_results=pd.DataFrame(loso(ids,scenes,a,hot)).assign(model_key=group)
            target=expected_loso.loc[expected_loso.model_key.eq(group)].set_index("scene_id").loc[scenes]
            np.testing.assert_allclose(scene_results.jaccard,target.jaccard,atol=1e-10,rtol=0,err_msg=group)
            held_out.append(scene_results)
            years=index.loc[scenes,"year"].to_numpy()
            temporal=loyo(ids,scenes,years,group,a,hot)
            annual_rows.append(temporal)
            checks=temporal.query("category == 'EA only'").dropna(subset=["p90_difference_vs_near_cutoff_c"])
            annual=checks.groupby("held_out_year").p90_difference_vs_near_cutoff_c.agg(["median","size"])
            refyear=expected_loyo.loc[expected_loyo.model_key.eq(group)].set_index("held_out_year")
            np.testing.assert_array_equal(annual.index,refyear.index.sort_values())
            np.testing.assert_allclose(annual["median"],refyear.loc[annual.index,"p90_difference_vs_near_cutoff_c"],atol=1e-6,rtol=0)
            np.testing.assert_array_equal(annual["size"],refyear.loc[annual.index,"comparable_scenes"])
            np.testing.assert_array_equal(annual["median"]>0,refyear.loc[annual.index,"positive_contrast"])
            subsets=scenarios(values,n,total,ids,cfg["support_sensitivity"],cfg["rank_sensitivity"])
            sensitivity.extend(dict(model_key=group,**r) for r in subsets)
        if full:
            cache[group]=dict(values=values,n=n,total=total,a=a,hot=hot,scene_ids=scenes)
    pd.DataFrame(rows).to_csv(out/"indicator_complementarity.csv",index=False)
    cells=pd.concat(cells,ignore_index=True)
    cells.to_parquet(out/"indicator_cell_membership.parquet",index=False)
    if robust:
        pd.concat(held_out,ignore_index=True).to_csv(out/"loso_verified.csv",index=False)
        temporal=pd.concat(annual_rows,ignore_index=True)
        temporal.to_csv(out/"loyo_verified.csv",index=False)
        temporal.dropna(subset=["p90_difference_vs_near_cutoff_c"]).groupby(
            ["model_key","held_out_year","category"],as_index=False).agg(
                comparable_scenes=("scene_id","size"),contrast_c=("p90_difference_vs_near_cutoff_c","median")
            ).to_csv(out/"loyo_annual_verified.csv",index=False)
        sensitivity=pd.DataFrame(sensitivity)
        source=pd.read_csv(root/"data/05_robustness/06_threshold_sensitivity.csv")
        keys=["model_key","support_fraction","selection_fraction"]
        joined=sensitivity.merge(source,on=keys,validate="1:1",suffixes=("_computed","_saved"))
        assert len(joined)==len(sensitivity)==len(source)
        for key in ("eligible_cells","selected_per_indicator","additional_to_TA_cells",
                    "jaccard_TA_EA","jaccard_TA_HF","jaccard_EA_HF"):
            np.testing.assert_allclose(joined[key+"_computed"],joined[key+"_saved"],rtol=0,atol=1e-10,err_msg=key)
        sensitivity.to_csv(out/"support_and_rank_sensitivity.csv",index=False)
        verify_resampling_inputs(root,cfg,out)
    if full:
        from resampling import resample
        folder=out/"full_resampling"
        (folder/"tables").mkdir(parents=True,exist_ok=True)
        (folder/"spatial_data").mkdir(exist_ok=True)
        resample(SimpleNamespace(cfg=cfg["resampling"],cache=cache,ids=ids,out=folder))
        keys=["model_key","n_sampled","repetition","scene_id"]
        archived=pd.read_csv(root/"data/05_robustness/06_sampled_scene_membership.csv")
        actual=pd.read_csv(folder/"tables/06_sampled_scene_membership.csv")
        pd.testing.assert_frame_equal(actual[keys],archived[keys])
        archived=pd.read_csv(root/"data/05_robustness/06_sample_size_repetitions.csv")
        actual=pd.read_csv(folder/"tables/06_sample_size_repetitions.csv")
        pd.testing.assert_frame_equal(actual,archived,check_exact=False,rtol=0,atol=1e-10)
    return cells


def verify_resampling_inputs(root,cfg,out):
    """Reproduce seeded sampled scene IDs and aggregate stored per-draw diagnostics."""
    archive=root/"data/05_robustness"
    saved=pd.read_csv(archive/"06_sampled_scene_membership.csv")
    order=pd.read_csv(root/"metadata/scene_column_order.csv")
    r=cfg["resampling"]
    rows=[]
    for gi,group in enumerate(r["groups"]):
        ids=order.loc[order.model_key.eq(group),"scene_id"].to_numpy()
        for size in r["sample_sizes"]:
            if size>len(ids):
                continue
            rng=np.random.default_rng(np.random.SeedSequence([r["seed"],gi,size,7]))
            actual=ids[np.concatenate([np.sort(rng.choice(len(ids),size=size,replace=False))
                                       for _ in range(r["repetitions"])])]
            subset=saved.loc[saved.model_key.eq(group)&saved.n_sampled.eq(size)]
            np.testing.assert_array_equal(actual,subset.scene_id)
            np.testing.assert_array_equal(subset.repetition,np.repeat(np.arange(1,201),size))
            rows.append(dict(model_key=group,sample_size=size,draws=r["repetitions"],membership_verified=True))
    pd.DataFrame(rows).to_csv(out/"resampling_draw_membership_verified.csv",index=False)


def other_city(config):
    config=config.resolve()
    base=config.parent
    cfg=json.loads(config.read_text(encoding="utf-8"))
    for field in ("support","rank_fraction","spatial_percentile","temporal_percentile"):
        if not 0<cfg[field]<1:
            raise ValueError(f"{field} must lie between zero and one")
    grid,_,_=grid_info(base,cfg)
    ids=grid.cell_id.astype(str).to_numpy()
    inventory=pd.read_csv(resolve(base,cfg["observation_inventory"]),dtype={"scene_id":str})
    if not {"scene_id","model_key"}<=set(inventory) or not inventory.scene_id.is_unique:
        raise ValueError("The city inventory requires unique scene_id and model_key columns")
    if set(inventory.model_key)!=set(cfg["groups"]):
        raise ValueError("Inventory model_key values differ from the configured groups")
    path=resolve(base,cfg["observations"])
    data=pd.read_parquet(path) if path.suffix==".parquet" else pd.read_csv(path,dtype={"scene_id":str,"grid_id":str})
    if not set(data.scene_id)<=set(inventory.scene_id):
        raise ValueError("The observation table includes unknown scene IDs")
    rows, summaries=[],[]
    for group in cfg["groups"]:
        scenes=inventory.loc[inventory.model_key.eq(group),"scene_id"].to_numpy(dtype=str)
        a,h=scene_arrays(data.loc[data.scene_id.isin(scenes)],ids,scenes,cfg["spatial_percentile"])
        values,n=calculate(a,h,cfg["temporal_percentile"])
        summary,classes=complementarity(values,n,len(scenes),ids,cfg["support"],cfg["rank_fraction"])
        rows.append(pd.DataFrame(dict(model_key=group,grid_id=ids,TA_c=values[:,0],EA_c=values[:,1],
                                      HF=values[:,2],valid_observations=n,membership_code=classes)))
        summaries.append(dict(model_key=group,**summary))
    out=base/"city_indicator_outputs"
    out.mkdir(exist_ok=True)
    pd.concat(rows,ignore_index=True).to_parquet(out/"indicators.parquet",index=False)
    pd.DataFrame(summaries).to_csv(out/"complementarity.csv",index=False)
    print(f"{cfg['study_area']}: TA, EA, HF and overlap written to {out}")


def execute(root,args):
    if args.city:
        other_city(args.city)
        return
    cfg=json.loads((root/"config/ljubljana.json").read_text(encoding="utf-8"))
    inv,grid=check(root,cfg)
    if args.check or args.section in ("3.1","4.1"):
        return
    out=root/"reproduced_outputs"
    out.mkdir(exist_ok=True)
    statuses=[]
    need_indicators=args.tables or args.all or args.full_resampling or args.section in (
        "3.2","3.3","3.4","3.6","4.2","4.3","4.5") or args.figure in (2,3,5)
    if need_indicators:
        robust=args.tables or args.all or args.section=="3.4" or args.figure==5
        cells=indicator_work(root,cfg,inv,grid,out,robust,args.full_resampling)
        statuses.append(("TA, EA, HF and complementarity","recomputed from analytical inputs"))
        if robust:
            statuses.append(("Support/rank, primary LOSO and LOYO","recomputed from analytical inputs"))
            statuses.append(("Clock-band LOYO and other hotspot sensitivities","archived results only"))
            statuses.append(("200-draw resampling","recomputed from analytical inputs" if args.full_resampling else "archived intermediate results"))
    if args.tables or args.all or args.section in ("3.5","4.4"):
        verify_models(root,cfg["groups"],out)
        statuses.append(("Table 4 metrics, GAM functions and TreeSHAP ranks","verified from archived predictions, coefficients and importance"))
    if args.tables or args.all or args.section in ("3.6","4.5"):
        verify_transect(root,cells,out)
        statuses.append(("Transect geometry, TA/EA/HF and contrasts","recomputed from analytical inputs"))
    if args.figures or args.all or args.figure:
        from render_figures import render
        if (args.figures or args.all) and not need_indicators:
            cells=indicator_work(root,cfg,inv,grid,out,robust=True)
        statuses.extend(render(root,out,grid,args.figure))
    for name,status in statuses:
        print(f"{status}: {name}")
    pd.DataFrame(statuses,columns=["analysis","status"]).to_csv(out/"run_status.csv",index=False)
    print(f"Outputs: {out}")
