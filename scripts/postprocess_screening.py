#!/usr/bin/env python3
"""Lightweight screening, paired-area, and global Pareto post-processing."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT
RESULTS = STUDY / "results" / "newbuild_screening_v2"
METRICS = RESULTS / "window_metrics_250m"
FLAGS = RESULTS / "screening_flags_250m"
TABLES = RESULTS / "tables"
PARETO = RESULTS / "pareto"

CLIMATE = {"dry_bulb": "db_degree_hours_30", "wet_bulb": "wb_degree_hours_21"}
WATER = {"baseline_water_stress": "bws_score", "baseline_water_depletion": "bwd_score", "drought_risk": "drr_score"}
BUFFER = {"strict": 30, "baseline": 20, "relaxed": 10}


def load_source():
    from screening_parameters import source_module
    return source_module()


def pareto_mask(values: np.ndarray) -> np.ndarray:
    if not np.isfinite(values).all():
        raise ValueError("Pareto objectives must be finite; separate incomplete records first")
    keep = np.ones(len(values), dtype=bool)
    for i in range(len(values)):
        dominated = np.all(values <= values[i], axis=1) & np.any(values < values[i], axis=1)
        if dominated.any():
            keep[i] = False
    return keep


def local_water_land_front(frame: pd.DataFrame, water_col: str) -> pd.DataFrame:
    """Return all windows tied on the 2-D water/land nondominated objective pairs."""
    valid = frame.loc[np.isfinite(frame[[water_col, "land_conversion_fraction"]]).all(axis=1)].copy()
    if valid.empty:
        return valid
    pairs = valid[[water_col, "land_conversion_fraction"]].drop_duplicates().sort_values(
        [water_col, "land_conversion_fraction"]
    )
    # For equal water risk, only the least land conversion can be efficient.
    pairs = pairs.groupby(water_col, as_index=False).land_conversion_fraction.min()
    previous_best = pairs.land_conversion_fraction.cummin().shift(fill_value=np.inf)
    efficient_pairs = pairs[pairs.land_conversion_fraction < previous_best]
    return valid.merge(efficient_pairs, on=[water_col, "land_conversion_fraction"], how="inner")


def flag_columns(frame: pd.DataFrame, scenario: str, profile: str, limits: dict) -> pd.DataFrame:
    prefix = f"{scenario}_{profile}"
    continuity_col = f"{scenario}_max_contiguous_{BUFFER[profile]}m_ha"
    flags = pd.DataFrame(index=frame.index)
    fractions = frame[["water_fraction", "wetland_fraction", "dense_developed_fraction", "building_fraction"]]
    valid_fractions = (np.isfinite(fractions) & fractions.ge(0) & fractions.le(1)).all(axis=1)
    valid_slope = np.isfinite(frame.mean_slope_percent) & frame.mean_slope_percent.ge(0)
    valid_area = np.isfinite(frame.area_ha) & frame.area_ha.gt(0)
    valid_boolean = frame[["protected_overlap", "major_road_crossing"]].isin([True, False]).all(axis=1)
    flags[f"{prefix}_fail_basic_data"] = ~(valid_fractions & valid_slope & valid_area & valid_boolean)
    valid_continuity = np.isfinite(frame[continuity_col]) & frame[continuity_col].ge(0)
    flags[f"{prefix}_fail_continuity_data"] = ~valid_continuity
    flags[f"{prefix}_fail_water"] = frame.water_fraction > limits["water"]
    flags[f"{prefix}_fail_wetland"] = frame.wetland_fraction > limits["wetland"]
    flags[f"{prefix}_fail_protected"] = frame.protected_overlap
    flags[f"{prefix}_fail_slope"] = frame.mean_slope_percent > limits["slope"]
    flags[f"{prefix}_fail_dense"] = frame.dense_developed_fraction > limits["dense"]
    flags[f"{prefix}_fail_building"] = frame.building_fraction > limits["building"]
    flags[f"{prefix}_fail_road"] = frame.major_road_crossing
    flags[f"{prefix}_fail_continuity"] = frame[continuity_col] < frame.area_ha * limits["continuity"]
    fail_cols = list(flags.columns)
    basic_cols = [c for c in fail_cols if "_fail_continuity" not in c]
    flags[f"{prefix}_basic_retained"] = ~flags[basic_cols].any(axis=1)
    flags[f"{prefix}_retained"] = ~flags[fail_cols].any(axis=1)
    return flags


def main() -> None:
    source = load_source()
    TABLES.mkdir(parents=True, exist_ok=True)
    PARETO.mkdir(parents=True, exist_ok=True)
    metric_files = sorted(METRICS.rglob("part-000.parquet"))
    if len(metric_files) != 192:
        raise RuntimeError(f"Expected 192 metric partitions, found {len(metric_files)}")

    audit_rows = []
    local_rows = []

    for metric_path in metric_files:
        frame = pd.read_parquet(metric_path)
        flag_frame = frame[["window_id", "study_area", "grid_ix", "grid_iy", "area_ha", "aspect_ratio", "orientation"]].copy()
        for scenario, profiles in (("newbuild", source.PROFILES), ("brownfield", source.BROWNFIELD)):
            for profile, limits in profiles.items():
                flags = flag_columns(frame, scenario, profile, limits)
                flag_frame = pd.concat([flag_frame, flags], axis=1)
                prefix = f"{scenario}_{profile}"
                fail_cols = [c for c in flags if c.startswith(prefix + "_fail_")]
                basic = flags[f"{prefix}_basic_retained"]
                retained = flags[f"{prefix}_retained"]
                for fail_col in fail_cols:
                    independent = int(flags[fail_col].sum())
                    after_basic = int((basic & flags[fail_col]).sum()) if fail_col.endswith("continuity") else np.nan
                    audit_rows.append({
                        "study_area": frame.study_area.iat[0], "area_ha": frame.area_ha.iat[0],
                        "aspect_ratio": frame.aspect_ratio.iat[0], "orientation": frame.orientation.iat[0],
                        "land_scenario": scenario, "profile": profile,
                        "condition": fail_col.removeprefix(prefix + "_fail_"), "tested_n": len(frame),
                        "failed_independent_n": independent, "failed_independent_pct": independent / len(frame) * 100,
                        "failed_after_other_basic_checks_n": after_basic,
                    })
                audit_rows.append({
                    "study_area": frame.study_area.iat[0], "area_ha": frame.area_ha.iat[0],
                    "aspect_ratio": frame.aspect_ratio.iat[0], "orientation": frame.orientation.iat[0],
                    "land_scenario": scenario, "profile": profile, "condition": "all",
                    "tested_n": len(frame), "failed_independent_n": int((~retained).sum()),
                    "failed_independent_pct": float((~retained).mean() * 100),
                    "failed_after_other_basic_checks_n": np.nan,
                })

                kept = frame.loc[retained].copy()
                if not kept.empty:
                    for water_name, water_col in WATER.items():
                        local = local_water_land_front(kept, water_col)
                        if local.empty:
                            continue
                        local["land_scenario"] = scenario
                        local["profile"] = profile
                        local["water_scenario"] = water_name
                        local["water_metric"] = water_col
                        local_rows.append(local)
        relative = metric_path.relative_to(METRICS)
        output_path = FLAGS / relative
        output_path.parent.mkdir(parents=True, exist_ok=True)
        flag_frame.to_parquet(output_path, index=False, compression="zstd")
        print("flags", relative, flush=True)

    audit = pd.DataFrame(audit_rows)
    audit.to_parquet(TABLES / "screening_failure_audit_v2.parquet", index=False, compression="zstd")

    # Pair areas only at centers present in all 10/25/50 ha scenarios.  Write
    # each study-area/shape result immediately to avoid holding the full paired
    # table in memory.
    pair_output = RESULTS / "common_center_transitions"
    pair_summary = []
    retained_columns = [
        f"{scenario}_{profile}_retained"
        for scenario in ("newbuild", "brownfield")
        for profile in ("strict", "baseline", "relaxed")
    ]
    paired_rows = 0
    model = source.module()
    for market, _, _ in model.MARKETS:
        market_slug = source.slug(market)
        for aspect, angle in source.SHAPES:
            merged = None
            for area in source.AREAS:
                path = (
                    FLAGS / f"area_ha={area:g}" / f"study_area={market_slug}"
                    / f"aspect_ratio={aspect}" / f"orientation={angle}" / "part-000.parquet"
                )
                part = pd.read_parquet(path, columns=["study_area", "grid_ix", "grid_iy"] + retained_columns)
                part = part.rename(columns={c: f"{c}_{area:g}ha" for c in retained_columns})
                merged = part if merged is None else merged.merge(part, on=["study_area", "grid_ix", "grid_iy"], how="inner")
            merged["aspect_ratio"] = aspect
            merged["orientation"] = angle
            for scenario in ("newbuild", "brownfield"):
                for profile in ("strict", "baseline", "relaxed"):
                    columns = [f"{scenario}_{profile}_retained_{area:g}ha" for area in source.AREAS]
                    transition = merged[columns].astype(int).astype(str).agg("->".join, axis=1)
                    merged[f"{scenario}_{profile}_transition"] = transition
                    counts = transition.value_counts()
                    pair_summary.extend({
                        "study_area": market, "aspect_ratio": aspect, "orientation": angle,
                        "land_scenario": scenario, "profile": profile, "transition": key,
                        "common_centers_n": int(value),
                    } for key, value in counts.items())
            output_path = pair_output / f"study_area={market_slug}" / f"aspect_ratio={aspect}" / f"orientation={angle}" / "part-000.parquet"
            output_path.parent.mkdir(parents=True, exist_ok=True)
            merged.to_parquet(output_path, index=False, compression="zstd")
            paired_rows += len(merged)
    pd.DataFrame(pair_summary).to_csv(TABLES / "common_center_area_transition_summary_v2.csv", index=False, encoding="utf-8-sig")

    # Global Pareto comparison across all eight study areas.
    local_minima = pd.concat(local_rows, ignore_index=True)
    front_rows = []
    config = ["area_ha", "aspect_ratio", "orientation", "land_scenario", "profile"]
    for key, subset in local_minima.groupby(config + ["water_scenario", "water_metric"], sort=True):
        water_name = key[-2]
        water_col = key[-1]
        for climate_name, climate_col in CLIMATE.items():
            valid = subset.dropna(subset=[climate_col, water_col, "land_conversion_fraction"]).copy()
            if valid.empty:
                continue
            objectives = valid[[climate_col, water_col, "land_conversion_fraction"]].drop_duplicates()
            efficient = objectives[pareto_mask(objectives.to_numpy())]
            selected = valid.merge(efficient, on=[climate_col, water_col, "land_conversion_fraction"], how="inner")
            selected["climate_scenario"] = climate_name
            selected["climate_metric"] = climate_col
            selected["climate_value"] = selected[climate_col]
            selected["water_value"] = selected[water_col]
            front_rows.append(selected)

    fronts = pd.concat(front_rows, ignore_index=True)
    front_keep = [
        "window_id", "study_area", "x_5070", "y_5070", "longitude", "latitude",
        "area_ha", "aspect_ratio", "orientation", "land_scenario", "profile",
        "candidate_spacing_m", "climate_scenario", "climate_metric", "climate_value",
        "water_scenario", "water_metric", "water_value", "land_conversion_fraction",
        "water_fraction", "wetland_fraction", "protected_overlap", "mean_slope_percent",
        "dense_developed_fraction", "building_area_ha", "building_count", "building_fraction",
        "major_road_crossing",
    ]
    fronts[front_keep].to_parquet(PARETO / "global_pareto_windows_v2.parquet", index=False, compression="zstd")
    counts = fronts.groupby(config + ["climate_scenario", "water_scenario", "study_area"]).size().rename("pareto_windows_n").reset_index()
    counts.to_csv(TABLES / "global_pareto_summary_v2.csv", index=False, encoding="utf-8-sig")

    membership = fronts.groupby(config + ["climate_scenario", "water_scenario"])["window_id"].agg(lambda x: frozenset(x)).reset_index()
    dry = membership[membership.climate_scenario == "dry_bulb"].drop(columns="climate_scenario").rename(columns={"window_id": "dry_ids"})
    wet = membership[membership.climate_scenario == "wet_bulb"].drop(columns="climate_scenario").rename(columns={"window_id": "wet_ids"})
    comparison = dry.merge(wet, on=config + ["water_scenario"], how="outer")
    comparison["identical"] = comparison.apply(lambda r: r.dry_ids == r.wet_ids, axis=1)
    comparison["dry_n"] = comparison.dry_ids.map(lambda x: len(x) if isinstance(x, frozenset) else 0)
    comparison["wet_n"] = comparison.wet_ids.map(lambda x: len(x) if isinstance(x, frozenset) else 0)
    comparison.drop(columns=["dry_ids", "wet_ids"]).to_csv(TABLES / "dry_wet_pareto_audit_v2.csv", index=False, encoding="utf-8-sig")
    if comparison.identical.all():
        raise RuntimeError("Audit failure: every dry-bulb and wet-bulb Pareto membership set is identical")

    run_audit = {
        "metric_partitions": len(metric_files), "candidate_spacing_m": 250,
        "common_center_rows": paired_rows, "global_pareto_rows": len(fronts),
        "dry_wet_all_identical": bool(comparison.identical.all()),
    }
    (TABLES / "postprocess_audit_v2.json").write_text(json.dumps(run_audit, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
