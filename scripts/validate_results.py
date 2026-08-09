#!/usr/bin/env python3
"""Independent checks for the v6 overlapping-window screening experiment."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio


STUDY = Path(__file__).resolve().parents[1]
SCRIPT = STUDY / "scripts" / "run_continuous_environmental_screening_v6.py"
RESULTS = STUDY / "results" / "continuous_screening_v7"
TABLES = RESULTS / "tables"
CACHE = STUDY / "data" / "raw" / "continuous_screening_v5"
RNG = np.random.default_rng(20260718)


def load_analysis_module():
    spec = importlib.util.spec_from_file_location("continuous_v5", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def add_check(checks: list[dict], name: str, passed: bool, detail: str) -> None:
    checks.append({"check": name, "pass": bool(passed), "detail": detail})


def direct_nlcd_check(frame: pd.DataFrame, module) -> tuple[float, int]:
    maximum_error = 0.0
    checked = 0
    for market, group in frame.groupby("market"):
        sample = group.sample(min(25, len(group)), random_state=20260718)
        path = CACHE / f"{module.slug(market)}_nlcd.tif"
        with rasterio.open(path) as source:
            values = source.read(1)
        for row in sample.itertuples():
            r = int(row.raster_row)
            c = int(row.raster_col)
            window = values[r - 12 : r + 12, c - 12 : c + 12]
            valid = window[window > 0]
            metrics = {
                "land_fraction": np.isin(valid, [21, 22, 23, 24, 31]).mean(),
                "open_water_fraction": np.isin(valid, [11]).mean(),
                "wetland_fraction": np.isin(valid, [90, 95]).mean(),
                "natural_vegetation_fraction": np.isin(valid, [41, 42, 43, 52, 71, 90, 95]).mean(),
            }
            for column, expected in metrics.items():
                maximum_error = max(maximum_error, abs(float(getattr(row, column)) - float(expected)))
            checked += 1
    return maximum_error, checked


def main() -> None:
    module = load_analysis_module()
    frame = pd.read_csv(TABLES / "source_overlapping_window_metrics.csv", low_memory=False)
    areas = pd.read_csv(TABLES / "table_pareto_investigation_areas_v5.csv")
    membership = pd.read_csv(TABLES / "table_pareto_window_membership_v5.csv")
    sensitivity = pd.read_csv(TABLES / "table_oat_sensitivity_v5.csv")
    coverage = pd.read_csv(TABLES / "table_spatial_coverage_v5.csv")
    campus_detail = pd.read_csv(TABLES / "table_existing_campus_consistency_detail_v5.csv")
    campus_summary = pd.read_csv(TABLES / "table_existing_campus_consistency_summary_v5.csv")
    center_comparison = pd.read_csv(TABLES / "table_center_point_vs_full_window_v5.csv")
    footprint_sensitivity = pd.read_csv(TABLES / "table_footprint_size_sensitivity_v5.csv")
    leave_one_out = pd.read_csv(TABLES / "table_leave_one_market_out_v5.csv")
    manifest = json.loads((RESULTS / "run_manifest_v5.json").read_text(encoding="utf-8"))
    checks: list[dict] = []

    add_check(checks, "market_count", frame.market.nunique() == 8, f"n={frame.market.nunique()}")
    add_check(checks, "window_count", len(frame) == 246066, f"n={len(frame)}")
    add_check(
        checks,
        "window_count_balance",
        frame.groupby("market").size().between(30750, 30770).all(),
        str(frame.groupby("market").size().to_dict()),
    )
    add_check(checks, "actual_window_area", abs(manifest["actual_window_area_ha"] - 50.0) < 1e-9,
              f"area={manifest['actual_window_area_ha']}")

    recomputed = module.add_feasibility(frame)
    exact = np.array_equal(
        recomputed.environmentally_retained.to_numpy(dtype=bool),
        frame.environmentally_retained.to_numpy(dtype=bool),
    )
    add_check(checks, "feasibility_recomputed", exact, f"retained={int(recomputed.environmentally_retained.sum())}")

    error, sample_n = direct_nlcd_check(frame, module)
    add_check(checks, "direct_full_pixel_nlcd", error < 1e-7, f"sample_n={sample_n}, max_error={error:.3g}")

    coverage_pivot = coverage.groupby("method").footprint_coverage_fraction.agg(["mean", "min", "max"])
    new_coverage = coverage_pivot.loc["500 m overlapping windows", "mean"]
    old_coverage = coverage_pivot.loc["10 km sparse grid", "mean"]
    add_check(
        checks,
        "coverage_improvement",
        new_coverage > 0.998 and old_coverage < 0.006,
        f"old={old_coverage:.6f}, new={new_coverage:.6f}",
    )
    new_p99 = coverage.loc[coverage.method == "500 m overlapping windows", "nearest_center_p99_m"].max()
    add_check(checks, "center_distance_p99", new_p99 < 350.0, f"max_market_p99={new_p99:.2f} m")

    retained = frame[frame.environmentally_retained].copy()
    expected_members: set[tuple[str, str]] = set()
    for scenario, climate in (("dry_bulb", "db_degree_hours_30"), ("wet_bulb", "wb_degree_hours_21")):
        front = module.efficient_front(retained, climate, "bws_score")
        expected_members |= {(scenario, key) for key in front.record_key}
    saved_members = set(zip(membership.scenario, membership.record_key))
    add_check(
        checks,
        "pareto_membership_recomputed",
        expected_members == saved_members,
        f"expected={len(expected_members)}, saved={len(saved_members)}",
    )
    area_member_total = int(areas.member_window_n.sum())
    add_check(
        checks,
        "area_members_cover_front",
        area_member_total == len(membership),
        f"area_members={area_member_total}, front_rows={len(membership)}",
    )
    add_check(
        checks,
        "area_geometry_positive",
        (areas.area_km2 >= 0.5 - 1e-8).all(),
        f"min_area={areas.area_km2.min():.6f} km2",
    )
    add_check(
        checks,
        "sensitivity_bounds",
        sensitivity.recovered_within_1km.astype(float).between(0, 1).all()
        and sensitivity.nearest_front_distance_km.dropna().ge(0).all(),
        f"rows={len(sensitivity)}, settings={sensitivity.setting_id.nunique()}",
    )
    cerf_common = sensitivity[sensitivity.setting_id == "safeguard_cerf_common"]
    expected_cerf_rows = len(areas)
    add_check(
        checks,
        "cerf_common_environment_scenario",
        len(cerf_common) == expected_cerf_rows
        and cerf_common.recovered_within_1km.astype(bool).all(),
        f"rows={len(cerf_common)}, expected={expected_cerf_rows}, recovered={cerf_common.recovered_within_1km.mean():.3f}",
    )
    add_check(
        checks,
        "center_point_full_window_comparison",
        int(center_comparison.candidate_window_n.sum()) == len(frame)
        and int(center_comparison.center_only_false_positive_n.sum()) > 0
        and int(center_comparison.full_only_false_negative_n.sum()) > 0,
        (
            f"center_only={int(center_comparison.center_only_false_positive_n.sum())}, "
            f"full_only={int(center_comparison.full_only_false_negative_n.sum())}"
        ),
    )
    add_check(
        checks,
        "footprint_size_sensitivity",
        len(footprint_sensitivity) == 2
        and footprint_sensitivity.footprint_area_ha.between(24.5, 25.5).all()
        and footprint_sensitivity.main_area_recovered_within_1km_fraction.between(0, 1).all(),
        (
            f"area_ha={footprint_sensitivity.footprint_area_ha.iloc[0]:.3f}, "
            f"recovery={footprint_sensitivity.main_area_recovered_within_1km_fraction.tolist()}"
        ),
    )
    add_check(
        checks,
        "leave_one_market_out_boundary",
        len(leave_one_out) == 16
        and leave_one_out.newly_admitted_market_n.ge(0).all()
        and leave_one_out.newly_admitted_market_n.gt(0).any(),
        f"settings={len(leave_one_out)}, changed={int(leave_one_out.newly_admitted_market_n.gt(0).sum())}",
    )
    source_campuses = pd.read_csv(module.CAMPUS_PATH, low_memory=False)
    source_campuses = source_campuses[source_campuses.high_confidence.astype(bool)]
    add_check(
        checks,
        "campus_consistency_population",
        len(campus_detail) == len(source_campuses) == 413
        and campus_detail.campus_id.nunique() == 413,
        f"source={len(source_campuses)}, matched={len(campus_detail)}, unique={campus_detail.campus_id.nunique()}",
    )
    add_check(
        checks,
        "campus_nearest_window_distance",
        campus_detail.nearest_window_distance_m.max() <= module.LATTICE_SPACING_M / np.sqrt(2.0) + 1e-6,
        f"maximum={campus_detail.nearest_window_distance_m.max():.3f} m",
    )
    failed = campus_detail[~campus_detail.environmentally_retained.astype(bool)]
    add_check(
        checks,
        "campus_failure_reasons_complete",
        failed.failed_conditions.fillna("").str.len().gt(0).all()
        and campus_detail[campus_detail.environmentally_retained.astype(bool)].failed_conditions.fillna("").eq("").all(),
        f"failed={len(failed)}, missing_reasons={failed.failed_conditions.fillna('').str.len().eq(0).sum()}",
    )
    summary_counts = campus_summary[["campus_n", "retained_n"]].sum()
    add_check(
        checks,
        "campus_summary_reconciles",
        int(summary_counts.campus_n) == len(campus_detail)
        and int(summary_counts.retained_n) == int(campus_detail.environmentally_retained.sum()),
        f"summary_n={int(summary_counts.campus_n)}, summary_retained={int(summary_counts.retained_n)}",
    )
    add_check(
        checks,
        "deprecated_stability_absent",
        "stability_class" not in areas.columns,
        "no high/moderate/low stability classification",
    )
    figures = [
        FIGURE for FIGURE in (
            RESULTS / "figures" / "fig2_continuous_screening.png",
            RESULTS / "figures" / "fig5_area_sensitivity.png",
        )
    ]
    add_check(checks, "figure_outputs", all(path.exists() for path in figures), str([str(path) for path in figures]))

    status = "PASS" if all(check["pass"] for check in checks) else "FAIL"
    report = {"status": status, "checks": checks}
    (RESULTS / "validation_report_v6.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = ["# Continuous screening v6 validation", "", f"**Status: {status}**", ""]
    lines.extend(
        f"- [{'x' if check['pass'] else ' '}] {check['check']}: {check['detail']}" for check in checks
    )
    (RESULTS / "validation_report_v6.md").write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    raise SystemExit(0 if status == "PASS" else 1)


if __name__ == "__main__":
    main()
