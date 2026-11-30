"""Common municipal-area screen for all sensors and both municipalities."""
import math

import numpy as np
from pyproj import Transformer
import shapely
from shapely.ops import transform

MINIMUM_COVERAGE = .5
AREA_CRS = "EPSG:3035"
GRID_CRS = "EPSG:3794"
POLICY = {"minimum_fraction": MINIMUM_COVERAGE, "denominator": "full_official_municipal_polygon",
          "area_crs": AREA_CRS, "grid_crs": GRID_CRS, "overpass_policy_version": 1}


def coverage_fraction(valid_area, municipality_area):
    if not (math.isfinite(municipality_area) and municipality_area > 0):
        raise ValueError("Municipal area must be finite and positive")
    if not (math.isfinite(valid_area) and 0 <= valid_area <= municipality_area * (1 + 1e-8)):
        raise ValueError("Invalid covered area")
    return min(valid_area / municipality_area, 1.)


def decision(valid_area, municipality_area):
    return coverage_fraction(valid_area, municipality_area) >= MINIMUM_COVERAGE


def choose_records(table):
    """Choose one confirmed eligible product per pass and municipality."""
    table = table.copy()
    eligible = table.status.eq("passes_polygon")
    table.loc[eligible & table.overpass_id.eq(""), "status"] = "overpass_unverified"
    known = table.loc[eligible & table.overpass_id.ne("")].sort_values(
        ["build","iteration","coverage_fraction","scene_id"], ascending=[False,False,False,True])
    versions = known.drop_duplicates(["overpass_id","native_scene"])
    selected = versions.sort_values(["coverage_fraction","scene_id"], ascending=[False,True]).drop_duplicates("overpass_id")
    table.loc[known.index, "status"] = "same_overpass_duplicate"
    table.loc[selected.index, "status"] = "included"
    table["selected_record_for_overpass"] = table.overpass_id.map(selected.set_index("overpass_id").scene_id)
    return table


def project(polygon, source, target):
    return transform(Transformer.from_crs(source, target, always_xy=True).transform, polygon)


def footprint_window(gt, width, height, native_polygon):
    if gt[2] or gt[4] or not gt[1] > 0 > gt[5]:
        raise ValueError("Expected a north-up raster")
    left, bottom, right, top = native_polygon.bounds
    x0 = max(0, math.floor((left - gt[0]) / gt[1]) - 1)
    x1 = min(width, math.ceil((right - gt[0]) / gt[1]) + 1)
    y0 = max(0, math.floor((top - gt[3]) / gt[5]) - 1)
    y1 = min(height, math.ceil((bottom - gt[3]) / gt[5]) + 1)
    return (x0, y0, x1, y1) if x0 < x1 and y0 < y1 else None


def pixel_areas(x_edges, y_edges, source_crs, area_polygon, inside, boundary):
    """Area intersecting the municipality for each pixel, with partial edge pixels."""
    xx, yy = np.meshgrid(x_edges, y_edges)
    xx, yy = Transformer.from_crs(source_crs, AREA_CRS, always_xy=True).transform(xx, yy)
    ax, ay = xx[:-1, :-1], yy[:-1, :-1]
    bx, by = xx[:-1, 1:] - ax, yy[:-1, 1:] - ay
    cx, cy = xx[1:, 1:] - ax, yy[1:, 1:] - ay
    dx, dy = xx[1:, :-1] - ax, yy[1:, :-1] - ay
    weights = np.where(inside, np.abs(bx*cy-by*cx+cx*dy-cy*dx)*.5, 0.)
    corners = np.stack([
        np.stack([ax[boundary], ay[boundary]], axis=-1),
        np.stack([xx[:-1, 1:][boundary], yy[:-1, 1:][boundary]], axis=-1),
        np.stack([xx[1:, 1:][boundary], yy[1:, 1:][boundary]], axis=-1),
        np.stack([xx[1:, :-1][boundary], yy[1:, :-1][boundary]], axis=-1),
    ], axis=1)
    if len(corners):
        # Restrict each vectorized intersection to a local strip of the polygon.
        # The strips have no effect on the result because they enclose whole pixels.
        rows = np.nonzero(boundary)[0] // 32
        clipped = np.empty(len(corners))
        for strip in np.unique(rows):
            selection = rows==strip
            local = corners[selection]
            west,south = local.min(axis=(0,1))
            east,north = local.max(axis=(0,1))
            polygon = area_polygon.intersection(shapely.box(west-1,south-1,east+1,north+1))
            clipped[selection] = shapely.area(shapely.intersection(shapely.polygons(local),polygon))
        weights[boundary] = clipped
    return weights
