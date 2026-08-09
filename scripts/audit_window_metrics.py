#!/usr/bin/env python3
"""Audit persisted 250 m window metric partitions and write a machine-readable report."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "derived"
DATA = RESULTS / "window_metrics_250m"
OUT = RESULTS / "tables" / "window_metrics_integrity_audit_v2.json"
MANIFEST = RESULTS / "tables" / "window_metrics_manifest_v2.csv"
MISSING_BY_AREA = RESULTS / "tables" / "window_metrics_missing_by_study_area_v2.csv"
REQUIRED = [
    "window_id", "record_key", "study_area", "grid_ix", "grid_iy",
    "x_5070", "y_5070", "longitude", "latitude", "distance_to_market_km",
    "raster_row", "raster_col", "area_ha", "aspect_ratio", "orientation",
    "candidate_spacing_m", "water_fraction", "wetland_fraction", "protected_overlap",
    "protected_fraction", "mean_slope_percent", "dense_developed_fraction", "building_area_ha",
    "building_count", "building_fraction", "major_road_crossing",
    "land_conversion_fraction", "bws_score", "bwd_score", "drr_score",
    "db_degree_hours_30", "wb_degree_hours_21",
    "newbuild_max_contiguous_10m_ha", "newbuild_max_contiguous_20m_ha",
    "newbuild_max_contiguous_30m_ha", "brownfield_max_contiguous_10m_ha",
    "brownfield_max_contiguous_20m_ha", "brownfield_max_contiguous_30m_ha",
]
WATER_COLUMNS = ["bws_score", "bwd_score", "drr_score"]
KEY_COLUMNS = ["study_area", "area_ha", "aspect_ratio", "orientation"]


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    files = sorted(DATA.rglob("part-000.parquet"))
    total = 0
    duplicate_keys_within_partitions = 0
    spacing_values = set()
    missing = {column: 0 for column in REQUIRED}
    checksums = {}
    manifest_rows = []
    missing_by_area_rows = []
    for path in files:
        frame = pd.read_parquet(path, columns=REQUIRED)
        total += len(frame)
        duplicate_n = int(frame.window_id.duplicated().sum())
        duplicate_keys_within_partitions += duplicate_n
        spacing_values.update(float(x) for x in frame.candidate_spacing_m.dropna().unique())
        partition_missing = {}
        for column in REQUIRED:
            count = int(frame[column].isna().sum())
            missing[column] += count
            partition_missing[column] = count
        relative_path = str(path.relative_to(RESULTS))
        checksum = digest(path)
        checksums[relative_path] = checksum
        partition_values = {}
        for column in KEY_COLUMNS:
            values = frame[column].dropna().unique()
            partition_values[column] = values[0] if len(values) == 1 else None
        x_values = np.sort(frame.x_5070.dropna().unique())
        y_values = np.sort(frame.y_5070.dropna().unique())
        x_steps = np.diff(x_values)
        y_steps = np.diff(y_values)
        x_step_min = float(x_steps.min()) if len(x_steps) else None
        x_step_max = float(x_steps.max()) if len(x_steps) else None
        y_step_min = float(y_steps.min()) if len(y_steps) else None
        y_step_max = float(y_steps.max()) if len(y_steps) else None
        manifest_rows.append({
            "path": relative_path,
            **partition_values,
            "rows": len(frame),
            "unique_window_ids": int(frame.window_id.nunique()),
            "duplicate_window_ids": duplicate_n,
            "candidate_spacing_m": (
                float(frame.candidate_spacing_m.iloc[0])
                if frame.candidate_spacing_m.nunique(dropna=False) == 1 else None
            ),
            "x_grid_step_min_m": x_step_min,
            "x_grid_step_max_m": x_step_max,
            "y_grid_step_min_m": y_step_min,
            "y_grid_step_max_m": y_step_max,
            **{f"missing_{column}": partition_missing[column] for column in REQUIRED},
            "bytes": path.stat().st_size,
            "sha256": checksum,
        })
        missing_by_area_rows.append({
            "study_area": partition_values["study_area"],
            "rows": len(frame),
            **{f"missing_{column}": partition_missing[column] for column in WATER_COLUMNS},
        })

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(MANIFEST, index=False, encoding="utf-8-sig")
    manifest_sha256 = digest(MANIFEST)
    dataset_manifest = "\n".join(
        f"{row.path}:{row.sha256}" for row in manifest.sort_values("path").itertuples()
    ).encode("utf-8")
    dataset_manifest_sha256 = hashlib.sha256(dataset_manifest).hexdigest()
    missing_by_area = (
        pd.DataFrame(missing_by_area_rows)
        .groupby("study_area", as_index=False)
        .sum(numeric_only=True)
    )
    missing_by_area.to_csv(MISSING_BY_AREA, index=False, encoding="utf-8-sig")

    parquet_glob = str(DATA / "**" / "part-000.parquet").replace("\\", "/")
    with duckdb.connect() as connection:
        unique_window_ids = int(connection.execute(
            "SELECT count(DISTINCT window_id) FROM read_parquet(?, hive_partitioning=false)",
            [parquet_glob],
        ).fetchone()[0])
    duplicate_keys_global = total - unique_window_ids
    non_water_missing = {
        column: count for column, count in missing.items()
        if column not in WATER_COLUMNS and count > 0
    }
    expected_partition_keys = 8 * 3 * 8
    coordinate_grid_is_250m = bool(
        np.allclose(manifest.x_grid_step_min_m, 250.0)
        and np.allclose(manifest.x_grid_step_max_m, 250.0)
        and np.allclose(manifest.y_grid_step_min_m, 250.0)
        and np.allclose(manifest.y_grid_step_max_m, 250.0)
    )
    report = {
        "partitions_expected": expected_partition_keys,
        "partitions_found": len(files), "rows": total,
        "unique_window_ids": unique_window_ids,
        "duplicate_window_ids_global": duplicate_keys_global,
        "duplicate_window_ids_within_partitions": duplicate_keys_within_partitions,
        "candidate_spacing_values_m": sorted(spacing_values),
        "coordinate_grid_is_250m": coordinate_grid_is_250m,
        "missing_values": missing, "sha256": checksums,
        "water_missing_values_are_coverage_gaps_not_imputed": True,
        "non_water_missing_values": non_water_missing,
        "manifest_csv": str(MANIFEST.relative_to(RESULTS)),
        "manifest_sha256": manifest_sha256,
        "dataset_manifest_sha256": dataset_manifest_sha256,
        "missing_by_study_area_csv": str(MISSING_BY_AREA.relative_to(RESULTS)),
        "passed": (
            len(files) == expected_partition_keys
            and len(manifest[KEY_COLUMNS].drop_duplicates()) == expected_partition_keys
            and duplicate_keys_global == 0
            and duplicate_keys_within_partitions == 0
            and spacing_values == {250.0}
            and coordinate_grid_is_250m
            and not non_water_missing
        ),
    }
    OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
    if not report["passed"]:
        raise RuntimeError(report)


if __name__ == "__main__":
    main()
