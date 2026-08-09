#!/usr/bin/env python3
"""Cluster corrected global Pareto windows and audit footprint-shape recovery."""
from __future__ import annotations

import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from shapely.geometry import MultiPoint


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "outputs" / "spatial"
PARETO = RESULTS / "pareto" / "global_pareto_windows_v2.parquet"
SPATIAL = RESULTS / "spatial"
TABLES = RESULTS / "tables"
CLUSTER_DISTANCE_M = 750.0
RECOVERY_DISTANCE_M = 1000.0
SHAPES = [(1, 0), (1, 45), (2, 0), (2, 45), (2, 90), (3, 0), (3, 45), (3, 90)]
GROUP = [
    "area_ha", "land_scenario", "profile", "climate_scenario",
    "water_scenario", "aspect_ratio", "orientation", "study_area",
]
BASE_CONFIG = ["area_ha", "land_scenario", "profile", "climate_scenario", "water_scenario"]


def labels_for(points: np.ndarray, tolerance: float) -> tuple[int, np.ndarray]:
    if len(points) == 1:
        return 1, np.array([0], dtype=np.int32)
    pairs = cKDTree(points).query_pairs(tolerance, output_type="ndarray")
    if len(pairs) == 0:
        return len(points), np.arange(len(points), dtype=np.int32)
    rows = np.r_[pairs[:, 0], pairs[:, 1], np.arange(len(points))]
    cols = np.r_[pairs[:, 1], pairs[:, 0], np.arange(len(points))]
    graph = coo_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(len(points), len(points)))
    return connected_components(graph, directed=False, return_labels=True)


def main() -> None:
    SPATIAL.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    columns = ["window_id", "x_5070", "y_5070", "longitude", "latitude"] + GROUP
    windows = pd.read_parquet(PARETO, columns=columns).drop_duplicates()
    membership_rows = []
    region_rows = []

    for key, group in windows.groupby(GROUP, sort=True):
        group = group.reset_index(drop=True)
        points = group[["x_5070", "y_5070"]].to_numpy()
        n_components, labels = labels_for(points, CLUSTER_DISTANCE_M)
        key_values = dict(zip(GROUP, key))
        for cluster_index in range(n_components):
            idx = np.flatnonzero(labels == cluster_index)
            cluster_points = points[idx]
            cluster_id = "::".join([
                str(key_values[c]) for c in GROUP
            ] + [f"c{cluster_index + 1:05d}"])
            members = group.iloc[idx]
            membership_rows.append(members[["window_id", "x_5070", "y_5070"]].assign(
                cluster_id=cluster_id, **key_values
            ))
            geometry = MultiPoint(cluster_points).convex_hull.buffer(125, cap_style="square")
            region_rows.append({
                **key_values, "cluster_id": cluster_id, "windows_n": len(idx),
                "centroid_x": float(cluster_points[:, 0].mean()),
                "centroid_y": float(cluster_points[:, 1].mean()),
                "geometry": geometry,
            })
        print("clustered", key, n_components, flush=True)

    membership = pd.concat(membership_rows, ignore_index=True)
    membership.to_parquet(TABLES / "pareto_cluster_membership_v2.parquet", index=False, compression="zstd")
    regions = gpd.GeoDataFrame(region_rows, geometry="geometry", crs=5070)
    regions.to_file(SPATIAL / "global_candidate_regions_v2.gpkg", layer="candidate_regions", driver="GPKG")
    regions.drop(columns="geometry").to_csv(TABLES / "candidate_region_summary_v2.csv", index=False, encoding="utf-8-sig")

    # A baseline cluster is recovered when an alternative footprint has a
    # corrected Pareto window within 1 km of at least one baseline member.
    recovery_rows = []
    baseline_regions = regions[(regions.aspect_ratio == 1) & (regions.orientation == 0)]
    for config_key, config_regions in baseline_regions.groupby(BASE_CONFIG, sort=True):
        config_filter = np.ones(len(windows), dtype=bool)
        for column, value in zip(BASE_CONFIG, config_key):
            config_filter &= windows[column].to_numpy() == value
        config_windows = windows.loc[config_filter]
        for study_area, area_regions in config_regions.groupby("study_area"):
            baseline_members = membership[
                membership.cluster_id.isin(area_regions.cluster_id)
            ]
            trees = {}
            for aspect, angle in SHAPES:
                alternative = config_windows[
                    (config_windows.study_area == study_area)
                    & (config_windows.aspect_ratio == aspect)
                    & (config_windows.orientation == angle)
                ]
                trees[(aspect, angle)] = cKDTree(alternative[["x_5070", "y_5070"]].to_numpy()) if len(alternative) else None
            for cluster_id, members in baseline_members.groupby("cluster_id"):
                points = members[["x_5070", "y_5070"]].to_numpy()
                row = dict(zip(BASE_CONFIG, config_key))
                row.update({"study_area": study_area, "baseline_cluster_id": cluster_id})
                recovered = []
                for aspect, angle in SHAPES:
                    tree = trees[(aspect, angle)]
                    hit = False if tree is None else bool(np.isfinite(tree.query(points, k=1, distance_upper_bound=RECOVERY_DISTANCE_M)[0]).any())
                    row[f"recovered_r{aspect}_o{angle}"] = hit
                    recovered.append(hit)
                if all(recovered):
                    category = "shape_robust"
                elif recovered[0] and not any(recovered[2:]):
                    category = "compact_only"
                else:
                    category = "aspect_or_orientation_sensitive"
                row["shape_category"] = category
                row["recovered_shapes_n"] = int(sum(recovered))
                recovery_rows.append(row)

    recovery = pd.DataFrame(recovery_rows)
    recovery.to_parquet(TABLES / "footprint_shape_recovery_v2.parquet", index=False, compression="zstd")
    recovery.groupby(BASE_CONFIG + ["study_area", "shape_category"]).size().rename("baseline_regions_n").reset_index().to_csv(
        TABLES / "footprint_shape_recovery_summary_v2.csv", index=False, encoding="utf-8-sig"
    )
    audit = {
        "cluster_distance_m": CLUSTER_DISTANCE_M,
        "recovery_distance_m": RECOVERY_DISTANCE_M,
        "pareto_membership_rows_n": int(len(windows)),
        "pareto_window_ids_unique_n": int(windows.window_id.nunique()),
        "candidate_regions_n": int(len(regions)),
        "baseline_regions_audited_n": int(len(recovery)),
        "shape_categories": recovery.shape_category.value_counts().to_dict(),
    }
    (TABLES / "spatial_postprocess_audit_v2.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
