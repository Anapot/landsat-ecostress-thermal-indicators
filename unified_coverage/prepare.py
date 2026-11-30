"""Build auditable scene and observation inputs from the local satellite archive."""
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys

import geopandas as gpd
import numpy as np
from osgeo import gdal
import pandas as pd
from pyproj import Transformer
from scipy.ndimage import binary_dilation
import shapely

from municipal_area import AREA_CRS, GRID_CRS, POLICY, choose_records, coverage_fraction, decision, footprint_window, pixel_areas, project

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from Maribor.prepare_maribor_inputs import inputs, TZ, landsat, eco, grid_ops

NUMBERS = {"Ljubljana": 61, "Maribor": 70}
gdal.UseExceptions()


def catalogue():
    pattern = re.compile(r"ECOv002_L2T_LSTE_(\d+)_(\d+)_([^_]+)_(\d{8}T\d{6})_(\d+)_(\d+)")
    rows = []
    for path in sorted((HERE/"inputs/cmr").glob("*.json")):
        for entry in json.loads(path.read_text(encoding="utf-8"))["feed"].get("entry", []):
            match = pattern.fullmatch(entry.get("producer_granule_id", ""))
            if match:
                orbit, native, tile, timestamp, build, iteration = match.groups()
                rows.append(dict(scene_id=timestamp, orbit=orbit, native_scene=native, tile=tile,
                                 build=int(build), iteration=int(iteration), granule=match.group(),
                                 time_start=entry["time_start"], time_end=entry["time_end"]))
    return pd.DataFrame(rows).drop_duplicates("granule")


def source_identity(scene, utc, group, matches):
    if group == "landsat_morning":
        platform, _, pathrow, *_ = scene.split("_")
        return dict(overpass_id=f"{platform}_{pathrow[:3]}_{utc.date()}", native_scene=pathrow,
                    build=0, iteration=0, identity="Landsat_platform_WRS_path_UTC_date",
                    native_granules=scene)
    filenames, starts = matches
    candidates = filenames.get(scene)
    method = "CMR_exact_product_timestamp"
    if candidates is None:
        candidates = starts.get(scene)
        method = "CMR_exact_catalogue_start_second"
    if candidates is None or candidates.orbit.nunique() != 1:
        return dict(overpass_id="", native_scene="", build=0, iteration=0,
                    identity="ambiguous_CMR_match" if candidates is not None else "no_exact_CMR_match",
                    native_granules="" if candidates is None else ";".join(sorted(candidates.granule)))
    row = candidates.iloc[0]
    versions=candidates[["native_scene","build","iteration"]].drop_duplicates()
    identified=len(versions)==1
    native="+".join(sorted(candidates.native_scene.unique()))
    return dict(overpass_id=f"ECOSTRESS_{row.orbit}", native_scene=native,
                build=row.build if identified else -1, iteration=row.iteration if identified else -1,
                identity=method if identified else method+"_orbit_verified_version_unresolved",
                native_granules=";".join(sorted(candidates.granule)))


def without_lst(known, matches):
    """Catalogue archive timestamps represented only by ancillary layers."""
    found={}
    for year in range(2018,2026):
        for path in (ROOT/"ECOSTRESS"/str(year)).rglob("ECO_L2T_LSTE.002_*.tif"):
            match=re.search(r"_(\d{8}T\d{6})_",path.name)
            if match and match[1] not in known:
                found.setdefault(match[1],path.name)
    for scene,source in sorted(found.items()):
        utc=datetime.strptime(scene,"%Y%m%dT%H%M%S").replace(tzinfo=timezone.utc)
        local=utc.astimezone(TZ)
        group=grid_ops.classify_time_group(local.strftime("%H:%M:%S"))[1]
        yield dict(scene_id=scene,model_key=group,year=local.year,utc_time=utc.isoformat(),
                   local_time=local.isoformat(),source=source,valid_cells=0,status="missing_LST_layer",
                   **source_identity(scene,utc,group,matches))


def add_incomplete_records(table, matches):
    missing=pd.DataFrame(without_lst(set(table.scene_id),matches))
    if missing.empty:
        return table
    return pd.concat([table,missing.assign(municipal_area_m2=table.municipal_area_m2.iloc[0])],
                     ignore_index=True)


def catalogue_matches(granules):
    starts=pd.to_datetime(granules.time_start,format="ISO8601",utc=True).dt.strftime("%Y%m%dT%H%M%S")
    return dict(tuple(granules.groupby("scene_id"))),dict(tuple(granules.groupby(starts)))


def grid_for(polygon):
    left, bottom, right, top = polygon.bounds
    x, y = np.meshgrid(np.arange(np.floor(left/100), np.ceil(right/100), dtype=int),
                       np.arange(np.floor(bottom/100), np.ceil(top/100), dtype=int))
    x, y = x.ravel(), y.ravel()
    entire = shapely.box(x*100, y*100, x*100+100, y*100+100)
    centered = shapely.contains_xy(polygon, x*100+50, y*100+50)
    boxes=entire[centered]
    shapely.prepare(polygon)
    edge=~shapely.covers(polygon,boxes)
    area=np.full(len(boxes),10000.)
    area[edge]=shapely.area(shapely.intersection(boxes[edge],polygon))
    grid = gpd.GeoDataFrame(
        {"cell_id": [f"{a}_{b}" for a,b in zip(x[centered], y[centered])],
         "municipal_cell_area_m2": area},
        geometry=boxes, crs=GRID_CRS)
    return grid


def geometry_for_raster(polygon, area_polygon, crs, gt, width, height):
    native = project(polygon, GRID_CRS, crs)
    window = footprint_window(gt, width, height, native)
    if window is None:
        return None
    x0,y0,x1,y1 = window
    x_edges = gt[0] + np.arange(x0,x1+1)*gt[1]
    y_edges = gt[3] + np.arange(y0,y1+1)*gt[5]
    x_center,y_center = np.meshgrid((x_edges[1:]+x_edges[:-1])/2, (y_edges[1:]+y_edges[:-1])/2)
    inside = shapely.contains_xy(native, x_center, y_center)
    # Intersect every pixel in a conservative band around the municipal boundary.
    # Rasterizing the boundary with ALL_TOUCHED also catches holes narrower than one pixel.
    from osgeo import ogr, osr
    raster = gdal.GetDriverByName("MEM").Create("", x1-x0, y1-y0, 1, gdal.GDT_Byte)
    raster.SetProjection(crs)
    raster.SetGeoTransform((x_edges[0],gt[1],0,y_edges[0],0,gt[5]))
    datasource = ogr.GetDriverByName("MEM").CreateDataSource("")
    srs = osr.SpatialReference()
    srs.ImportFromWkt(crs)
    layer = datasource.CreateLayer("edge", srs, ogr.wkbUnknown)
    feature = ogr.Feature(layer.GetLayerDefn())
    feature.SetGeometry(ogr.CreateGeometryFromWkb(native.boundary.wkb))
    layer.CreateFeature(feature)
    gdal.RasterizeLayer(raster, [1], layer, burn_values=[1], options=["ALL_TOUCHED=TRUE"])
    edge = binary_dilation(raster.ReadAsArray().astype(bool))
    area = pixel_areas(x_edges, y_edges, crs, area_polygon, inside, edge)
    gx,gy = Transformer.from_crs(crs, GRID_CRS, always_xy=True).transform(x_center,y_center)
    cell_x = np.floor(gx/100).astype(np.int32)
    cell_y = np.floor(gy/100).astype(np.int32)
    return window, area, inside, cell_x, cell_y


def observations_for(city, polygon, sources, identities, matches, output=None):
    out = output if output is not None else HERE/"results"/city
    out.mkdir(parents=True, exist_ok=True)
    area_polygon = project(shapely.segmentize(polygon, 25), GRID_CRS, AREA_CRS)
    total_area = area_polygon.area
    grid = grid_for(polygon)
    grid.to_file(out/"grid.gpkg", layer="grid", index=False)
    gpd.GeoDataFrame({"city":[city]},geometry=[polygon],crs=GRID_CRS).to_file(out/"boundary.gpkg",layer="boundary",index=False)
    grid_ids = set(grid.cell_id)
    cache = {}
    records, observations = [], []
    for number, (scene, utc, group, paths) in enumerate(sources,1):
        if number%100==0:
            print(f"{city}: screening archive record {number}/{len(sources)}",flush=True)
        local = utc.astimezone(TZ)
        record = dict(scene_id=scene, model_key=group, year=local.year,
                      utc_time=utc.astimezone(timezone.utc).isoformat(), local_time=local.isoformat(),
                      source=str(paths[0]).split("/")[-1], municipal_area_m2=total_area,
                      valid_area_m2=np.nan, coverage_fraction=np.nan, valid_cells=0,
                      status="outside_season", **identities[scene])
        records.append(record)
        if not (2018 <= local.year <= 2025 and (6,1) <= (local.month,local.day) <= (9,1)):
            continue
        if any(p is None for p in paths):
            record["status"] = "missing_required_layer"
            continue
        datasets = [gdal.Open(str(p)) for p in paths]
        signatures = [(d.GetProjection(),d.GetGeoTransform(),d.RasterXSize,d.RasterYSize) for d in datasets]
        signature = signatures[0]
        if any(key != signature for key in signatures[1:]):
            record["status"] = "unaligned_input_layers"
            continue
        if signature not in cache:
            if len(cache) >= 20:
                cache.pop(next(iter(cache)))
            cache[signature] = geometry_for_raster(polygon, area_polygon, *signature)
        item = cache[signature]
        if item is None:
            record.update(valid_area_m2=0., coverage_fraction=0., status="outside_raster_extent")
            continue
        (x0,y0,x1,y1), weights, inside, cx, cy = item
        arrays = []
        for ds in datasets:
            band = ds.GetRasterBand(1)
            arrays.extend([band.ReadAsArray(x0,y0,x1-x0,y1-y0),band.GetNoDataValue()])
        if group == "landsat_morning":
            mask,_ = landsat.build_valid_mask(*arrays)
            celsius = landsat.apply_temperature_unit(arrays[0],"celsius")[0]
        else:
            mask,_ = eco.build_clean_mask(*arrays)
            celsius = eco.apply_temperature_unit(arrays[0],"celsius")[0]
        valid = mask & np.isfinite(celsius)
        covered = float(weights[valid].sum())
        record.update(valid_area_m2=covered, coverage_fraction=coverage_fraction(covered,total_area),
                      status="below_50_percent")
        if not decision(covered,total_area):
            continue
        usable = valid & inside
        frame = pd.DataFrame({"x":cx[usable],"y":cy[usable],"lst":celsius[usable]})
        stats = frame.groupby(["x","y"]).lst.agg(
            lst_median_c="median",lst_mean_c="mean",valid_pixel_count="size").reset_index()
        stats["grid_id"] = stats.x.astype(str)+"_"+stats.y.astype(str)
        stats = stats.loc[stats.grid_id.isin(grid_ids)].drop(columns=["x","y"])
        record.update(valid_cells=len(stats),status="passes_polygon" if len(stats) else "no_analytical_cells")
        observations.append(stats.assign(scene_id=scene,valid=True))
    table = choose_records(pd.DataFrame(records))
    if output is None:
        table=add_incomplete_records(table,matches)
    table.to_csv(out/"scene_audit.csv",index=False)
    selected = table.query("status == 'included'")
    selected.to_csv(out/"scene_inventory.csv",index=False)
    frames = pd.concat(observations,ignore_index=True)
    frames.loc[frames.scene_id.isin(selected.scene_id)].to_parquet(out/"scene_cells.parquet",index=False)
    if output is None:
        (out/"coverage_policy.json").write_text(json.dumps(POLICY,indent=2),encoding="utf-8")
    print(city, len(grid), f"{total_area/1e6:.3f} km2", table.groupby(["model_key","status"]).size().to_string(),flush=True)


def main():
    official = gpd.read_file(HERE/"inputs/gurs_obcine.geojson").to_crs(GRID_CRS)
    granules = catalogue()
    granules.to_csv(HERE/"inputs/cmr_crosswalk.csv",index=False)
    matches = catalogue_matches(granules)
    sources = list(inputs())
    identities = {scene:source_identity(scene,utc,group,matches) for scene,utc,group,_ in sources}
    for city, code in NUMBERS.items():
        row = official.loc[official.SIFRA.astype(int).eq(code)]
        if len(row)!=1 or row.iloc[0].NAZIV.casefold()!=city.casefold() or not row.geometry.is_valid.all():
            raise ValueError(f"Invalid GURS municipality {code} ({city})")
        observations_for(city,row.geometry.iloc[0],sources,identities,matches)


if __name__ == "__main__":
    main()
