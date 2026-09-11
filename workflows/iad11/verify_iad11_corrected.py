import json
from collections import deque
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask, rasterize

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data_sources/iad11"
OUT = ROOT / "iad11_position_recovery_corrected"


def flood_area(mask, pixel_area):
    remaining = set(map(tuple, np.argwhere(mask)))
    largest = 0
    while remaining:
        queue = deque([remaining.pop()])
        count = 0
        while queue:
            row, column = queue.popleft()
            count += 1
            for row_step in (-1, 0, 1):
                for column_step in (-1, 0, 1):
                    neighbour = (row + row_step, column + column_step)
                    if neighbour in remaining:
                        remaining.remove(neighbour)
                        queue.append(neighbour)
        largest = max(largest, count)
    return largest * pixel_area


def main():
    frame = gpd.read_file(OUT / "iad11_window_results.gpkg", layer="windows")
    old = pd.read_csv(ROOT / "iad11_position_recovery/iad11_window_results.csv")
    county = gpd.read_file(DATA / "loudoun_county_boundary_census2020.geojson").to_crs(5070).geometry.union_all()
    project = gpd.read_file(DATA / "parcel_203354208000.geojson").to_crs(5070).geometry.union_all()
    with rasterio.open(DATA / "nlcd_annual_landcover_2019_loudoun.tif") as source:
        codes, transform = source.read(1), source.transform
    with rasterio.open(DATA / "usgs_3dep_slope_percent_loudoun_30m.tif") as source:
        slopes = source.read(1)
    buildings = gpd.read_file(DATA / "loudoun_buildings_2020_snapshot_epsg3857.geojson").to_crs(5070)
    roads = pd.concat([gpd.read_file(DATA / filename).to_crs(5070) for filename in (
        "tiger2020_road_layer_1_clipped_loudoun.geojson", "tiger2020_road_layer_3_clipped_loudoun.geojson")])
    protected = gpd.read_file(DATA / "padus2_1_gap1_2_loudoun_county.geojson").to_crs(5070)

    def burn(geometries):
        return rasterize([(geometry, 1) for geometry in geometries], out_shape=codes.shape,
                         transform=transform, all_touched=True, dtype="uint8") > 0

    building_mask = burn(buildings.geometry)
    road_mask = burn(roads.geometry)
    protected_mask = burn(protected.geometry)
    buffer_mask = burn(roads.geometry.buffer(20))
    available = ~np.isin(codes, [0, 11, 90, 95]) & ~building_mask & ~protected_mask & ~buffer_mask
    sample = pd.concat([frame.nsmallest(12, "distance_to_project_centroid_m"), frame.sample(20, random_state=20260907)]).drop_duplicates("window_id")
    sample_records = []
    for _, record in sample.iterrows():
        mask = geometry_mask([record.geometry], out_shape=codes.shape, transform=transform, invert=True)
        row_indices, column_indices = np.where(mask)
        row_slice = slice(row_indices.min(), row_indices.max() + 1)
        column_slice = slice(column_indices.min(), column_indices.max() + 1)
        direct = {
            "sampled_cells": int(mask.sum()),
            "open_water_fraction": float(np.mean(codes[mask] == 11)),
            "wetland_fraction": float(np.isin(codes[mask], [90, 95]).mean()),
            "dense_developed_fraction": float(np.isin(codes[mask], [23, 24]).mean()),
            "land_conversion_fraction": 1 - float(np.isin(codes[mask], [21, 22, 23, 24, 31]).mean()),
            "mean_slope_percent": float(np.mean(slopes[mask], dtype=float)),
            "major_road_crossing": bool(road_mask[mask].any()),
            "protected_overlap": bool(protected_mask[mask].any()),
            "max_contiguous_available_ha": flood_area((mask & available)[row_slice, column_slice], abs(transform.a * transform.e) / 10000),
        }
        candidates = buildings[buildings.geometry.intersects(record.geometry)]
        direct["building_fraction"] = candidates.geometry.intersection(record.geometry).area.sum() / 250000
        mismatches = [key for key, value in direct.items() if not np.isclose(value, record[key], atol=1e-10, rtol=1e-10)]
        sample_records.append({"window_id": record.window_id, "mismatches": mismatches})
    retained = frame[frame.land_screen_retained]
    pareto_checks = {}
    for suffix in ("bws", "bwd", "drr"):
        pairs = retained[[suffix + "_score", "land_conversion_fraction"]].drop_duplicates().sort_values([suffix + "_score", "land_conversion_fraction"])
        best_land = float("inf")
        efficient = set()
        for risk, land in pairs.itertuples(index=False, name=None):
            if land < best_land:
                efficient.add((risk, land))
                best_land = land
        expected = retained.apply(lambda record: (record[suffix + "_score"], record.land_conversion_fraction) in efficient, axis=1)
        pareto_checks[suffix] = bool(np.array_equal(expected, retained["pareto_" + suffix])) and not bool(frame.loc[~frame.land_screen_retained, "pareto_" + suffix].any())
    joined = frame.drop(columns="geometry").merge(old, on="window_id", suffixes=("_new", "_old"), validate="one_to_one")
    changed = joined.land_screen_retained_new != joined.land_screen_retained_old
    joined.loc[changed].to_csv(OUT / "changed_land_decisions.csv", index=False)
    expected_flags = ((frame.open_water_fraction <= .05) & (frame.wetland_fraction <= .05)
        & ~frame.protected_overlap & (frame.mean_slope_percent <= 10) & (frame.dense_developed_fraction <= .1)
        & (frame.building_fraction <= .02) & ~frame.major_road_crossing & (frame.max_contiguous_available_ha >= 20))
    checks = {
        "full_raster_reference_32_windows": all(not record["mismatches"] for record in sample_records),
        "independent_pareto": all(pareto_checks.values()),
        "all_land_flags_recomputed": bool(np.array_equal(expected_flags, frame.land_screen_retained)),
        "all_footprints_inside_county": bool(frame.geometry.apply(county.covers).all()),
        "all_footprints_25ha": bool(np.allclose(frame.geometry.area, 250000)),
        "centres_on_original_250m_lattice": bool(((frame.x_5070 % 250 == 0) & (frame.y_5070 % 250 == 0)).all()),
        "unchanged_candidate_set": len(joined) == len(frame) == len(old),
    }
    evidence = frame[(frame.project_coverage_fraction >= .5) & (frame.distance_to_project_centroid_m <= 1000)]
    evidence.drop(columns="geometry").to_csv(OUT / "project_overlap_windows.csv", index=False)
    report = {"checks": checks, "sample_checks": sample_records, "pareto_checks": pareto_checks,
              "changed_land_decisions": int(changed.sum()),
              "newly_retained": int((joined.land_screen_retained_new & ~joined.land_screen_retained_old).sum()),
              "newly_excluded": int((~joined.land_screen_retained_new & joined.land_screen_retained_old).sum()),
              "sampled_cell_range": [int(frame.sampled_cells.min()), int(frame.sampled_cells.max())],
              "project_overlap_windows": evidence.drop(columns="geometry").to_dict("records")}
    (OUT / "independent_implementation_audit.json").write_text(json.dumps(report, indent=2))
    print(json.dumps({key: value for key, value in report.items() if key != "sample_checks"}, indent=2))
    if not all(checks.values()):
        raise RuntimeError("Implementation verification failed")


if __name__ == "__main__":
    main()
