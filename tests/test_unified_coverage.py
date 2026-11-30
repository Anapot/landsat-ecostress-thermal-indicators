import math
from pathlib import Path
import sys
import unittest

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely import box

UNIFIED = Path(__file__).resolve().parents[1]/"unified_coverage"
sys.path.insert(0,str(UNIFIED))
from municipal_area import AREA_CRS, GRID_CRS, choose_records, coverage_fraction, decision, footprint_window, pixel_areas, project


class UnifiedCoverageTests(unittest.TestCase):
    def test_actual_polygon_area_with_partial_pixels_and_footprint(self):
        # A municipality 3 m wide starts halfway inside the first raster pixel.
        municipality = box(.5,0,3.5,1)
        gt = (0,1,0,1,0,-1)
        self.assertEqual(footprint_window(gt,2,1,municipality),(0,0,2,1))
        weights = pixel_areas([0,1,2],[1,0],AREA_CRS,municipality,
                              np.ones((1,2),bool),np.ones((1,2),bool))
        np.testing.assert_allclose(weights,[[.5,1.]])
        self.assertEqual(coverage_fraction(weights.sum(),municipality.area),.5)
        self.assertTrue(decision(weights.sum(),municipality.area))
        self.assertFalse(decision(weights[0,0],municipality.area))
        self.assertFalse(decision(np.nextafter(1.5,0),municipality.area))
        self.assertEqual(coverage_fraction(0,municipality.area),0)

    def test_duplicate_prefers_newer_eligible_version_and_rejects_unknown(self):
        table=pd.DataFrame([
            ["older","orbit","012",712,1,.96,"passes_polygon"],
            ["newer","orbit","012",712,2,.91,"passes_polygon"],
            ["latest_below","orbit","012",712,3,.49,"below_50_percent"],
            ["other_tile_scene","orbit","013",712,2,.87,"passes_polygon"],
            ["unverified","","",0,0,.99,"passes_polygon"],
        ],columns=["scene_id","overpass_id","native_scene","build","iteration","coverage_fraction","status"])
        result=choose_records(table).set_index("scene_id")
        self.assertEqual(result.loc["newer","status"],"included")
        self.assertEqual(result.loc["older","status"],"same_overpass_duplicate")
        self.assertEqual(result.loc["latest_below","status"],"below_50_percent")
        self.assertEqual(result.loc["other_tile_scene","selected_record_for_overpass"],"newer")
        self.assertEqual(result.loc["unverified","status"],"overpass_unverified")

    def test_bundled_municipal_inventories(self):
        official=gpd.read_file(UNIFIED/"inputs/gurs_obcine.geojson").to_crs(GRID_CRS)
        for city,code in (("Ljubljana",61),("Maribor",70)):
            with self.subTest(city=city):
                base=UNIFIED/"results"/city
                audit=pd.read_csv(base/"scene_audit.csv",dtype={"native_scene":str})
                inventory=pd.read_csv(base/"scene_inventory.csv",dtype={"native_scene":str})
                boundary=gpd.read_file(base/"boundary.gpkg").geometry.iloc[0]
                self.assertTrue(boundary.equals(official.loc[official.SIFRA.eq(code)].geometry.item()))
                area=project(boundary.segmentize(25),GRID_CRS,AREA_CRS).area
                self.assertTrue(audit.municipal_area_m2.map(lambda v:math.isclose(v,area,rel_tol=1e-12)).all())
                measurable=audit.dropna(subset=["coverage_fraction"])
                np.testing.assert_allclose(measurable.coverage_fraction,
                    measurable.valid_area_m2/measurable.municipal_area_m2,rtol=0,atol=1e-12)
                self.assertTrue(inventory.coverage_fraction.ge(.5).all())
                self.assertTrue(inventory.overpass_id.notna().all() and inventory.overpass_id.is_unique)
                self.assertTrue(audit.query("coverage_fraction < .5").status.isin(
                    ["below_50_percent","outside_raster_extent"]).all())
                pair=audit.set_index("scene_id").loc[["20190614T144128","20190614T144129"]]
                self.assertTrue(pair.overpass_id.eq("ECOSTRESS_05328").all())
                self.assertEqual(list(pair.status),["included","same_overpass_duplicate"])
                pd.testing.assert_frame_equal(inventory,audit.query("status == 'included'").reset_index(drop=True))
                rows=pd.read_parquet(base/"scene_cells.parquet",columns=["scene_id","grid_id"])
                self.assertEqual(set(rows.scene_id),set(inventory.scene_id))
                self.assertFalse(rows.duplicated().any())

    def test_revised_analysis_artifacts(self):
        base=UNIFIED/"results"
        comparison=pd.read_csv(base/"ljubljana_maribor.csv")
        self.assertEqual(len(comparison),10)
        for city in ("Ljubljana","Maribor"):
            with self.subTest(city=city):
                folder=base/city
                grid=gpd.read_file(folder/"grid.gpkg")
                member=pd.read_parquet(folder/"indicator_cell_membership.parquet")
                inventory=pd.read_csv(folder/"scene_inventory.csv")
                self.assertEqual(len(member),len(grid)*5)
                self.assertTrue(member.HF.dropna().between(0,1).all())
                self.assertFalse(member.duplicated(["grid_id","model_key"]).any())
                for group,frame in member.groupby("model_key"):
                    n=int(inventory.model_key.eq(group).sum())
                    valid=frame[["TA_c","EA_c","HF"]].notna().all(axis=1)&frame.valid_observations.ge(math.ceil(n/2))
                    np.testing.assert_array_equal(frame.membership_code.ne(8),valid)
                    for bit in (1,2,4):
                        self.assertEqual(int(((frame.membership_code&bit)!=0).sum()),math.ceil(valid.sum()/10))
                draws=pd.read_csv(folder/"tables/06_sample_size_repetitions.csv")
                self.assertTrue(draws.groupby(["model_key","n_sampled"]).size().eq(200).all())
                self.assertEqual(len(pd.read_csv(folder/"support_and_rank_sensitivity.csv")),60)
                self.assertEqual(len(pd.read_csv(folder/"loso.csv")),len(inventory))
                self.assertEqual(len(pd.read_csv(folder/"loso_threshold_sensitivity.csv")),36*len(inventory))


if __name__=="__main__":
    unittest.main()
