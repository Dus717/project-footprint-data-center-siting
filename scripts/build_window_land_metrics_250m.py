#!/usr/bin/env python3
"""Persist complete 250 m window-level land metrics for reusable post-processing."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time

import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio.features import rasterize


ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT
SOURCE_SCRIPT = STUDY / "scripts" / "run_newbuild_land_screening_v1.py"
BASE_RESULTS = STUDY / "results" / "continuous_screening_v7"
CACHE = ROOT / "data" / "site_selection" / "cache" / "continuous_screening_v5"
NUMBA_CACHE = STUDY / "results" / "newbuild_screening_v2" / "numba_cache"
OUTPUT = STUDY / "results" / "newbuild_screening_v2" / "window_metrics_250m"
MANIFEST = STUDY / "results" / "newbuild_screening_v2" / "tables" / "window_metrics_manifest_v2.csv"


def load_source():
    NUMBA_CACHE.mkdir(parents=True, exist_ok=True)
    os.environ["NUMBA_CACHE_DIR"] = str(NUMBA_CACHE)
    spec = importlib.util.spec_from_file_location("land_screen", SOURCE_SCRIPT)
    source = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = source
    spec.loader.exec_module(source)
    return source


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def partition_path(source, market: str, area: float, aspect: int, angle: int) -> Path:
    return (
        OUTPUT
        / f"area_ha={area:g}"
        / f"study_area={source.slug(market)}"
        / f"aspect_ratio={aspect}"
        / f"orientation={angle}"
        / "part-000.parquet"
    )


def valid_existing(path: Path) -> bool:
    if not path.exists() or path.stat().st_size == 0:
        return False


def water_risk_arrays(source, market: str, shape: tuple[int, int], transform):
    """Rasterize valid Aqueduct attributes onto the analysis grid."""
    path = CACHE / f"{source.slug(market)}_aqueduct.geojson"
    aqueduct = gpd.read_file(path).to_crs(5070)
    arrays = {}
    for column in ("bws_score", "bwd_score", "drr_score"):
        if column not in aqueduct.columns:
            raise KeyError(f"Missing {column} in {path}")
        valid = aqueduct[
            aqueduct.geometry.notna()
            & ~aqueduct.geometry.is_empty
            & aqueduct[column].notna()
            & np.isfinite(aqueduct[column])
            & (aqueduct[column] >= 0)
        ]
        arrays[column] = rasterize(
            (
                (geometry, float(value))
                for geometry, value in zip(valid.geometry, valid[column])
            ),
            out_shape=shape,
            transform=transform,
            fill=np.nan,
            dtype="float32",
        )
    return arrays
    required = {
        "window_id", "study_area", "area_ha", "aspect_ratio", "orientation",
        "candidate_spacing_m", "water_fraction", "wetland_fraction",
        "protected_overlap", "mean_slope_percent", "dense_developed_fraction",
        "building_area_ha", "building_count", "building_fraction",
        "major_road_crossing", "land_conversion_fraction", "bws_score",
        "bwd_score", "drr_score", "db_degree_hours_30", "wb_degree_hours_21",
        "newbuild_max_contiguous_10m_ha", "newbuild_max_contiguous_20m_ha",
        "newbuild_max_contiguous_30m_ha", "brownfield_max_contiguous_10m_ha",
        "brownfield_max_contiguous_20m_ha", "brownfield_max_contiguous_30m_ha",
    }
    try:
        return required.issubset(pd.read_parquet(path, columns=None).columns)
    except Exception:
        return False


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--force", action="store_true",
        help="Recompute every partition instead of reusing valid persisted files.",
    )
    parser.add_argument("--study-area", help="Optional study-area name or slug filter.")
    parser.add_argument("--area", type=float, help="Optional project-area filter in ha.")
    parser.add_argument("--aspect", type=int, help="Optional aspect-ratio filter.")
    parser.add_argument("--orientation", type=int, help="Optional orientation filter.")
    parser.add_argument("--timings", action="store_true", help="Print per-stage timings.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    source = load_source()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    base = pd.read_csv(BASE_RESULTS / "tables" / "source_overlapping_window_metrics.csv", low_memory=False)
    climate_columns = [c for c in base.columns if c.startswith(("db_", "wb_"))]
    manifest_rows = []
    selected_markets = [
        market for market, _, _ in source.module().MARKETS
        if args.study_area is None
        or args.study_area.lower() in {market.lower(), source.slug(market)}
    ]
    selected_areas = [area for area in source.AREAS if args.area is None or area == args.area]
    selected_shapes = [
        (aspect, angle) for aspect, angle in source.SHAPES
        if (args.aspect is None or aspect == args.aspect)
        and (args.orientation is None or angle == args.orientation)
    ]

    for market, lon, lat in source.module().MARKETS:
        if market not in selected_markets:
            continue
        model = source.module()
        layers = source.load_layers(model, market)
        cx, cy = model.Transformer.from_crs(4326, 5070, always_xy=True).transform(lon, lat)
        representative = base[base.market == market].iloc[0]
        attributes = {c: representative[c] for c in climate_columns}
        water_arrays = water_risk_arrays(source, market, layers["nlcd"].shape, layers["transform"])

        for area in selected_areas:
            for aspect, angle in selected_shapes:
                partition_started = time.perf_counter()
                path = partition_path(source, market, area, aspect, angle)
                if not args.force and valid_existing(path):
                    frame = pd.read_parquet(path, columns=["window_id"])
                    manifest_rows.append({
                        "study_area": market, "area_ha": area, "aspect_ratio": aspect,
                        "orientation": angle, "candidate_spacing_m": source.CANDIDATE_SPACING_M,
                        "rows": len(frame), "path": str(path.relative_to(STUDY)),
                        "bytes": path.stat().st_size, "sha256": sha256(path), "status": "reused",
                    })
                    print("reused", market, area, aspect, angle, flush=True)
                    continue

                dr, dc = source.offsets(area, aspect, angle, model.PIXEL_SIZE_M)
                frame = source.centers(model, market, cx, cy, layers["transform"], area, aspect)
                h, w = layers["nlcd"].shape
                rr = frame.raster_row.to_numpy()
                cc = frame.raster_col.to_numpy()
                inside = (
                    (rr + int(dr.min()) >= 0) & (rr + int(dr.max()) < h)
                    & (cc + int(dc.min()) >= 0) & (cc + int(dc.max()) < w)
                )
                frame = frame.loc[inside].reset_index(drop=True)
                for key, value in attributes.items():
                    frame[key] = value

                raster_rows = frame.raster_row.to_numpy(dtype=int)
                raster_cols = frame.raster_col.to_numpy(dtype=int)
                for column, array in water_arrays.items():
                    frame[column] = array[raster_rows, raster_cols]

                frame["study_area"] = market
                frame["area_ha"] = area
                frame["aspect_ratio"] = aspect
                frame["orientation"] = angle
                frame["candidate_spacing_m"] = source.CANDIDATE_SPACING_M
                frame["window_id"] = (
                    frame.record_key + f"::a{area:g}::r{aspect}::o{angle}"
                )
                frame["water_fraction"] = source.sums(frame, layers["nlcd"] == 11, dr, dc, mean=True)
                frame["wetland_fraction"] = source.sums(
                    frame, np.isin(layers["nlcd"], [90, 95]), dr, dc, mean=True
                )
                frame["protected_fraction"] = source.sums(frame, layers["protected"], dr, dc, mean=True)
                frame["protected_overlap"] = frame.protected_fraction > 0
                frame["mean_slope_percent"] = source.sums(frame, layers["slope"], dr, dc, mean=True)
                frame["dense_developed_fraction"] = source.sums(
                    frame, np.isin(layers["nlcd"], [23, 24]), dr, dc, mean=True
                )
                frame["building_area_ha"] = source.sums(frame, layers["building_area"], dr, dc) / 10000
                frame["building_count"] = source.sums(frame, layers["building_count"], dr, dc)
                frame["building_fraction"] = frame.building_area_ha / area
                frame["major_road_crossing"] = source.sums(frame, layers["road"], dr, dc) > 0
                frame["land_conversion_fraction"] = 1 - source.sums(
                    frame, np.isin(layers["nlcd"], [21, 22, 23, 24, 31]), dr, dc, mean=True
                )
                if args.timings:
                    print("timing basic_metrics_s", round(time.perf_counter() - partition_started, 3), flush=True)

                for profile, buffer_m in (("relaxed", 10), ("baseline", 20), ("strict", 30)):
                    restricted = (
                        (layers["nlcd"] == 11) | np.isin(layers["nlcd"], [90, 95])
                        | (layers["protected"] > 0) | (layers["roadbuf"][profile] > 0)
                    )
                    for scenario in ("newbuild", "brownfield"):
                        continuity_started = time.perf_counter()
                        available = ~restricted if scenario == "brownfield" else ~(
                            restricted | (layers["building_mask"] > 0)
                        )
                        frame[f"{scenario}_max_contiguous_{buffer_m}m_ha"] = source.continuity(
                            frame, available, dr, dc, model.PIXEL_SIZE_M
                        )
                        if args.timings:
                            print(
                                "timing continuity_s", profile, scenario,
                                round(time.perf_counter() - continuity_started, 3), flush=True,
                            )

                keep = [
                    "window_id", "record_key", "study_area", "grid_ix", "grid_iy",
                    "x_5070", "y_5070", "longitude", "latitude", "distance_to_market_km",
                    "raster_row", "raster_col", "area_ha", "aspect_ratio", "orientation",
                    "candidate_spacing_m", "water_fraction", "wetland_fraction",
                    "protected_fraction", "protected_overlap", "mean_slope_percent",
                    "dense_developed_fraction", "building_area_ha", "building_count",
                    "building_fraction", "major_road_crossing", "land_conversion_fraction",
                    "bws_score", "bwd_score", "drr_score", "db_degree_hours_30",
                    "wb_degree_hours_21", "newbuild_max_contiguous_10m_ha",
                    "newbuild_max_contiguous_20m_ha", "newbuild_max_contiguous_30m_ha",
                    "brownfield_max_contiguous_10m_ha", "brownfield_max_contiguous_20m_ha",
                    "brownfield_max_contiguous_30m_ha",
                ]
                path.parent.mkdir(parents=True, exist_ok=True)
                temporary_path = path.with_suffix(".parquet.tmp")
                frame[keep].to_parquet(temporary_path, index=False, compression="zstd")
                temporary_path.replace(path)
                manifest_rows.append({
                    "study_area": market, "area_ha": area, "aspect_ratio": aspect,
                    "orientation": angle, "candidate_spacing_m": source.CANDIDATE_SPACING_M,
                    "rows": len(frame), "path": str(path.relative_to(STUDY)),
                    "bytes": path.stat().st_size, "sha256": sha256(path), "status": "computed",
                })
                pd.DataFrame(manifest_rows).to_csv(MANIFEST, index=False, encoding="utf-8-sig")
                print("saved", market, area, aspect, angle, len(frame), flush=True)
                if args.timings:
                    print("timing partition_total_s", round(time.perf_counter() - partition_started, 3), flush=True)

    manifest = pd.DataFrame(manifest_rows)
    audit = {
        "candidate_spacing_m": source.CANDIDATE_SPACING_M,
        "partitions": int(len(manifest)),
        "rows": int(manifest.rows.sum()),
        "unique_partition_keys": int(
            manifest[["study_area", "area_ha", "aspect_ratio", "orientation"]]
            .drop_duplicates().shape[0]
        ),
        "expected_partitions": len(selected_markets) * len(selected_areas) * len(selected_shapes),
    }
    (MANIFEST.parent / "window_metrics_audit_v2.json").write_text(
        json.dumps(audit, indent=2), encoding="utf-8"
    )
    if audit["partitions"] != audit["expected_partitions"]:
        raise RuntimeError(f"Incomplete window metric partitions: {audit}")


if __name__ == "__main__":
    main()
