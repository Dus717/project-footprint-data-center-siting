#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask, rasterize
from rasterio.windows import from_bounds
from scipy.ndimage import label
from shapely.geometry import box
from shapely.strtree import STRtree


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data_sources" / "iad11"
OUT = ROOT / "iad11_position_recovery_corrected"
PROTOCOL = ROOT / "iad11_position_recovery_protocol.json"

SIDE_M = 500.0
HALF_M = SIDE_M / 2
SPACING_M = 250.0
NOMINAL_AREA_HA = 25.0
RECOVERY_DISTANCE_M = 1000.0
RECOVERY_COVERAGE = 0.50


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def largest_component_ha(available: np.ndarray, pixel_area_ha: float) -> float:
    components, count = label(available, structure=np.ones((3, 3), dtype=np.uint8))
    if count == 0:
        return 0.0
    sizes = np.bincount(components.ravel())[1:]
    return float(sizes.max() * pixel_area_ha)


def pareto_mask(values: np.ndarray) -> np.ndarray:
    keep = np.ones(len(values), dtype=bool)
    for index in range(len(values)):
        dominated = np.all(values <= values[index], axis=1) & np.any(values < values[index], axis=1)
        keep[index] = not dominated.any()
    return keep


def tree_geometries(tree: STRtree, geometries: np.ndarray, query_geometry):
    hits = tree.query(query_geometry)
    if len(hits) == 0:
        return []
    first = hits[0]
    if isinstance(first, (int, np.integer)):
        return [geometries[int(value)] for value in hits]
    return list(hits)


def main() -> None:
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    OUT.mkdir(parents=True, exist_ok=True)

    county = gpd.read_file(DATA / "loudoun_county_boundary_census2020.geojson").to_crs(5070)
    project = gpd.read_file(DATA / "parcel_203354208000.geojson").to_crs(5070)
    buildings = gpd.read_file(DATA / "loudoun_buildings_2020_snapshot_epsg3857.geojson").to_crs(5070)
    roads = pd.concat([
        gpd.read_file(DATA / "tiger2020_road_layer_1_clipped_loudoun.geojson").to_crs(5070),
        gpd.read_file(DATA / "tiger2020_road_layer_3_clipped_loudoun.geojson").to_crs(5070),
    ], ignore_index=True)
    roads = gpd.GeoDataFrame(roads, geometry="geometry", crs=5070)
    protected = gpd.read_file(DATA / "padus2_1_gap1_2_loudoun_county.geojson").to_crs(5070)
    water = gpd.read_file(DATA / "aqueduct30_2019_loudoun_county.gpkg").to_crs(5070)

    county_geometry = county.geometry.union_all()
    project_geometry = project.geometry.union_all()
    project_centroid = project_geometry.centroid
    building_geometries = np.array([geometry for geometry in buildings.geometry if geometry is not None and not geometry.is_empty], dtype=object)
    road_geometries = np.array([geometry for geometry in roads.geometry if geometry is not None and not geometry.is_empty], dtype=object)
    building_tree = STRtree(building_geometries)

    with rasterio.open(DATA / "nlcd_annual_landcover_2019_loudoun.tif") as source:
        nlcd = source.read(1)
        transform = source.transform
        crs = source.crs
        raster_shape = source.shape
    with rasterio.open(DATA / "usgs_3dep_slope_percent_loudoun_30m.tif") as source:
        slope = source.read(1).astype(float)
        if source.crs != crs or source.shape != raster_shape or source.transform != transform:
            raise RuntimeError("NLCD and slope grids are not aligned")

    protected_raster = rasterize(
        ((geometry, 1) for geometry in protected.geometry if geometry is not None and not geometry.is_empty),
        out_shape=raster_shape,
        transform=transform,
        fill=0,
        all_touched=True,
        dtype="uint8",
    )
    building_raster = rasterize(
        ((geometry, 1) for geometry in building_geometries),
        out_shape=raster_shape,
        transform=transform,
        fill=0,
        all_touched=True,
        dtype="uint8",
    )
    road_buffer_raster = rasterize(
        ((geometry.buffer(20.0), 1) for geometry in road_geometries),
        out_shape=raster_shape,
        transform=transform,
        fill=0,
        all_touched=True,
        dtype="uint8",
    )
    road_centerline_raster = rasterize(
        ((geometry, 1) for geometry in road_geometries),
        out_shape=raster_shape, transform=transform, fill=0,
        all_touched=True, dtype="uint8",
    )

    min_x, min_y, max_x, max_y = county_geometry.bounds
    x_values = np.arange(math.ceil((min_x + HALF_M) / SPACING_M) * SPACING_M, max_x - HALF_M + 1e-6, SPACING_M)
    y_values = np.arange(math.ceil((min_y + HALF_M) / SPACING_M) * SPACING_M, max_y - HALF_M + 1e-6, SPACING_M)
    footprints = []
    for y in y_values:
        for x in x_values:
            footprint = box(x - HALF_M, y - HALF_M, x + HALF_M, y + HALF_M)
            if county_geometry.covers(footprint):
                footprints.append((x, y, footprint))

    rows = []
    pixel_area_ha = abs(transform.a * transform.e) / 10_000.0
    water_columns = ["bws_score", "bwd_score", "drr_score"]
    water_points = gpd.GeoDataFrame(
        {"window_index": np.arange(len(footprints))},
        geometry=[item[2].centroid for item in footprints],
        crs=5070,
    )
    water_join = gpd.sjoin(water_points, water[water_columns + ["geometry"]], how="left", predicate="intersects")
    for _, group in water_join.groupby("window_index"):
        if any(group[column].nunique(dropna=False) > 1 for column in water_columns):
            raise RuntimeError("Conflicting basin assignments at a candidate centre")
    water_join = water_join.loc[~water_join.index.duplicated(keep="first")].set_index("window_index")

    for index, (x, y, footprint) in enumerate(footprints):
        window = from_bounds(*footprint.bounds, transform=transform)
        r0 = max(0, math.floor(window.row_off))
        c0 = max(0, math.floor(window.col_off))
        r1 = min(raster_shape[0], math.ceil(window.row_off + window.height))
        c1 = min(raster_shape[1], math.ceil(window.col_off + window.width))
        local_transform = rasterio.windows.transform(rasterio.windows.Window(c0, r0, c1 - c0, r1 - r0), transform)
        local_mask = geometry_mask(
            [footprint], out_shape=(r1 - r0, c1 - c0), transform=local_transform,
            invert=True, all_touched=False,
        )
        local_codes = nlcd[r0:r1, c0:c1]
        local_slopes = slope[r0:r1, c0:c1]
        values = local_codes[local_mask]
        slopes = local_slopes[local_mask]
        valid = np.isin(values, [11, 12, 21, 22, 23, 24, 31, 41, 42, 43, 52, 71, 81, 82, 90, 95]) & np.isfinite(slopes)
        denominator = len(values)
        if not valid.all():
            raise RuntimeError("Incomplete land data: do not silently shrink the footprint denominator")
        if denominator == 0:
            continue
        values = values[valid]
        open_water = float(np.mean(values == 11))
        wetland = float(np.mean(np.isin(values, [90, 95])))
        dense = float(np.mean(np.isin(values, [23, 24])))
        developed_barren = float(np.mean(np.isin(values, [21, 22, 23, 24, 31])))
        protected_overlap = bool(np.any(protected_raster[r0:r1, c0:c1][local_mask][valid] > 0))
        mean_slope = float(np.nanmean(slopes[valid]))

        building_hits = tree_geometries(building_tree, building_geometries, footprint)
        building_area_ha = sum(candidate.intersection(footprint).area for candidate in building_hits if candidate.intersects(footprint)) / 10_000.0
        building_fraction = building_area_ha / NOMINAL_AREA_HA
        major_road_crossing = bool(np.any(road_centerline_raster[r0:r1, c0:c1][local_mask]))

        local_available_2d = (
            local_mask
            & (local_codes > 0)
            & ~np.isin(local_codes, [11, 90, 95])
            & (protected_raster[r0:r1, c0:c1] == 0)
            & (building_raster[r0:r1, c0:c1] == 0)
            & (road_buffer_raster[r0:r1, c0:c1] == 0)
        )
        contiguous_ha = largest_component_ha(local_available_2d, pixel_area_ha)

        failures = []
        if open_water > 0.05: failures.append("open_water")
        if wetland > 0.05: failures.append("wetland")
        if protected_overlap: failures.append("protected_land")
        if mean_slope > 10.0: failures.append("slope")
        if dense > 0.10: failures.append("dense_development")
        if building_fraction > 0.02: failures.append("buildings")
        if major_road_crossing: failures.append("major_road")
        if contiguous_ha < 20.0: failures.append("continuity")

        intersection_area = footprint.intersection(project_geometry).area
        project_coverage = intersection_area / project_geometry.area
        iou = intersection_area / footprint.union(project_geometry).area
        row = {
            "window_id": f"iad11_{int(x)}_{int(y)}",
            "sampled_cells": denominator,
            "x_5070": x,
            "y_5070": y,
            "distance_to_project_centroid_m": math.hypot(x - project_centroid.x, y - project_centroid.y),
            "project_coverage_fraction": project_coverage,
            "project_iou": iou,
            "open_water_fraction": open_water,
            "wetland_fraction": wetland,
            "protected_overlap": protected_overlap,
            "mean_slope_percent": mean_slope,
            "dense_developed_fraction": dense,
            "building_area_ha": building_area_ha,
            "building_fraction": building_fraction,
            "major_road_crossing": major_road_crossing,
            "max_contiguous_available_ha": contiguous_ha,
            "land_conversion_fraction": 1.0 - developed_barren,
            "land_screen_retained": len(failures) == 0,
            "failure_reasons": ";".join(failures),
            "bws_score": float(water_join.loc[index, "bws_score"]) if index in water_join.index else np.nan,
            "bwd_score": float(water_join.loc[index, "bwd_score"]) if index in water_join.index else np.nan,
            "drr_score": float(water_join.loc[index, "drr_score"]) if index in water_join.index else np.nan,
            "geometry": footprint,
        }
        rows.append(row)

    frame = gpd.GeoDataFrame(rows, geometry="geometry", crs=5070)
    retained = frame[frame.land_screen_retained].copy()
    for water_column in water_columns:
        column = f"pareto_{water_column.removesuffix('_score')}"
        frame[column] = False
        valid = retained.dropna(subset=[water_column, "land_conversion_fraction"])
        if not valid.empty:
            unique_pairs = valid[[water_column, "land_conversion_fraction"]].drop_duplicates()
            efficient = unique_pairs.loc[pareto_mask(unique_pairs.to_numpy())]
            efficient_keys = set(map(tuple, efficient.to_numpy()))
            frame.loc[valid.index, column] = [tuple(value) in efficient_keys for value in valid[[water_column, "land_conversion_fraction"]].to_numpy()]

    spatial_success = (frame.project_coverage_fraction >= RECOVERY_COVERAGE) & (frame.distance_to_project_centroid_m <= RECOVERY_DISTANCE_M)
    primary_hits = frame[frame.land_screen_retained & spatial_success]
    summary = {
        "protocol_sha256": sha256(PROTOCOL),
        "script_sha256": sha256(Path(__file__)),
        "climate_treatment": "One regional climate value is common to all windows; adding either finite dry-bulb or wet-bulb value leaves dominance unchanged. No climate degree-hours were calculated in this land/water case test.",
        "rasterization": "Pixel-centre footprint mask; all-touched buildings, protected areas, roads and road buffers. Case raster resolution approximately 30 m, not the original 29.4628 m grid.",
        "candidate_windows": int(len(frame)),
        "land_screen_retained_windows": int(frame.land_screen_retained.sum()),
        "primary_recovery_success": bool(len(primary_hits)),
        "primary_recovery_hits": int(len(primary_hits)),
        "nearest_retained_center_m": float(retained.distance_to_project_centroid_m.min()) if len(retained) else None,
        "maximum_retained_project_coverage_fraction": float(retained.project_coverage_fraction.max()) if len(retained) else None,
        "maximum_retained_project_iou": float(retained.project_iou.max()) if len(retained) else None,
        "pareto": {},
        "interpretation": "Primary recovery tests the land-screening module. Pareto recovery is a stricter secondary diagnostic because actual development also depends on excluded infrastructure, ownership, and permitting information."
    }
    for water_column in water_columns:
        column = f"pareto_{water_column.removesuffix('_score')}"
        pareto = frame[frame[column]]
        hits = pareto[spatial_success.loc[pareto.index]]
        summary["pareto"][water_column] = {
            "windows": int(len(pareto)),
            "recovery_success": bool(len(hits)),
            "recovery_hits": int(len(hits)),
            "nearest_center_m": float(pareto.distance_to_project_centroid_m.min()) if len(pareto) else None,
            "maximum_project_coverage_fraction": float(pareto.project_coverage_fraction.max()) if len(pareto) else None,
        }

    frame.drop(columns="geometry").to_csv(OUT / "iad11_window_results.csv", index=False)
    frame.to_file(OUT / "iad11_window_results.gpkg", layer="windows", driver="GPKG")
    gpd.GeoDataFrame(project[[column for column in project.columns if column != "geometry"]], geometry=[project_geometry], crs=5070).to_file(
        OUT / "iad11_window_results.gpkg", layer="project", driver="GPKG"
    )
    (OUT / "iad11_position_recovery_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
