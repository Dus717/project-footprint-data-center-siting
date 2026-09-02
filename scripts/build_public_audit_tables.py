"""Build compact reviewer-audit tables from the frozen derived result tables."""
from itertools import product
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "derived"


def recalculate_checks():
    transitions = pd.read_csv(DATA / "common_center_area_transition_summary_v2.csv")
    regions = pd.read_csv(DATA / "candidate_region_summary_v2.csv")
    shapes = pd.read_csv(DATA / "footprint_shape_recovery_summary_v2.csv")
    pareto = pd.read_csv(DATA / "global_pareto_summary_v2.csv")
    failures = pd.read_csv(DATA / "manuscript_audit" / "baseline_independent_failures_v3.csv")
    temperature = pd.read_csv(
        DATA / "sensitivity" / "temperature_threshold" / "temperature_threshold_summary_v1.csv"
    )
    clustering = pd.read_csv(
        DATA / "sensitivity" / "clustering_distance" / "clustering_distance_summary_v1.csv"
    )

    shape_configs = [
        (10, 1, 0), (25, 1, 0),
        (50, 1, 0), (50, 1, 45), (50, 2, 0), (50, 2, 45),
        (50, 2, 90), (50, 3, 0), (50, 3, 45), (50, 3, 90),
    ]
    keys = ["area_ha", "aspect_ratio", "orientation", "land_scenario", "profile", "climate_scenario"]
    sets = {
        key: tuple(sorted(set(group.study_area)))
        for key, group in pareto.groupby(keys + ["water_scenario"])
    }
    configurations = [tuple(shape) + tuple(rest) for shape, rest in product(
        shape_configs,
        product(["brownfield", "newbuild"], ["baseline", "relaxed", "strict"], ["dry_bulb", "wet_bulb"]),
    )]
    comparisons = [
        ("water_stress_vs_water_depletion", "baseline_water_stress", "baseline_water_depletion"),
        ("water_stress_vs_drought_risk", "baseline_water_stress", "drought_risk"),
        ("water_depletion_vs_drought_risk", "baseline_water_depletion", "drought_risk"),
    ]
    pairwise = []
    for name, left, right in comparisons:
        count = sum(sets.get(c + (left,), ()) != sets.get(c + (right,), ()) for c in configurations)
        pairwise.append({"comparison": name, "different_n": count, "denominator_n": len(configurations)})
    pd.DataFrame(pairwise).to_csv(DATA / "water_risk_pairwise_120.csv", index=False)

    base_transitions = transitions[
        (transitions.aspect_ratio == 1)
        & (transitions.orientation == 0)
        & (transitions.land_scenario == "newbuild")
        & (transitions.profile == "baseline")
    ]
    common_centres = int(base_transitions.common_centers_n.sum())
    retained_windows = {
        area: int(base_transitions.loc[
            base_transitions.transition.str.split("->").str[index].eq("1"),
            "common_centers_n",
        ].sum())
        for index, area in enumerate((10, 25, 50))
    }
    retention = {
        area: round(100 * retained_windows[area] / common_centres, 2)
        for area in (10, 25, 50)
    }

    base_regions = regions[
        (regions.land_scenario == "newbuild")
        & (regions.profile == "baseline")
        & (regions.water_scenario == "baseline_water_stress")
        & (regions.aspect_ratio == 1)
        & (regions.orientation == 0)
    ]
    region_counts = base_regions.groupby(["climate_scenario", "area_ha"]).size()

    base_shapes = shapes[
        (shapes.area_ha == 50)
        & (shapes.land_scenario == "newbuild")
        & (shapes.profile == "baseline")
        & (shapes.climate_scenario == "dry_bulb")
        & (shapes.water_scenario == "baseline_water_stress")
    ]
    shape_counts = base_shapes.groupby("shape_category").baseline_regions_n.sum()

    base_pareto = pareto[
        (pareto.area_ha == 50)
        & (pareto.aspect_ratio == 1)
        & (pareto.orientation == 0)
        & (pareto.land_scenario == "newbuild")
        & (pareto.profile == "baseline")
        & (pareto.water_scenario == "baseline_water_stress")
    ].groupby("climate_scenario").pareto_windows_n.sum()

    failure_rates = {
        condition: round(100 * group.failed_independent_n.sum() / group.tested_n.sum(), 3)
        for condition, group in failures.groupby("condition")
    }
    continuity = failures[failures.condition.eq("continuity")]
    continuity_added = round(
        100 * continuity.failed_after_other_basic_checks_n.fillna(0).sum() / continuity.tested_n.sum(), 4
    )

    temperature_lookup = {
        (row.temperature_scenario, int(row.threshold_c)): (int(row.pareto_windows_n), int(row.candidate_regions_n))
        for row in temperature.itertuples()
    }
    clustering_lookup = {
        (row.climate_scenario, int(row.clustering_distance_m)): int(row.candidate_regions_n)
        for row in clustering.itertuples()
    }

    # Expected manuscript values are checked against values recomputed from the
    # included frozen derived tables.
    checks = [
        ("common_candidate_centres", 984968, common_centres, "count"),
        ("retained_windows_10ha", 239872, retained_windows[10], "count"),
        ("retained_windows_25ha", 224183, retained_windows[25], "count"),
        ("retained_windows_50ha", 210082, retained_windows[50], "count"),
        ("retention_rate_10ha", 24.35, retention[10], "percent"),
        ("retention_rate_25ha", 22.76, retention[25], "percent"),
        ("retention_rate_50ha", 21.33, retention[50], "percent"),
        ("dry_candidate_areas_10ha", 85, region_counts.get(("dry_bulb", 10), 0), "count"),
        ("dry_candidate_areas_25ha", 72, region_counts.get(("dry_bulb", 25), 0), "count"),
        ("dry_candidate_areas_50ha", 28, region_counts.get(("dry_bulb", 50), 0), "count"),
        ("wet_candidate_areas_10ha", 36, region_counts.get(("wet_bulb", 10), 0), "count"),
        ("wet_candidate_areas_25ha", 17, region_counts.get(("wet_bulb", 25), 0), "count"),
        ("wet_candidate_areas_50ha", 1, region_counts.get(("wet_bulb", 50), 0), "count"),
        ("shape_robust_50ha_dry", 3, shape_counts.get("shape_robust", 0), "count"),
        ("shape_sensitive_50ha_dry", 20, shape_counts.get("aspect_or_orientation_sensitive", 0), "count"),
        ("compact_only_50ha_dry", 5, shape_counts.get("compact_only", 0), "count"),
        ("pareto_windows_50ha_dry", 58, base_pareto.get("dry_bulb", 0), "count"),
        ("pareto_windows_50ha_wet", 2, base_pareto.get("wet_bulb", 0), "count"),
        ("failure_continuity", 55.446, failure_rates.get("continuity", 0), "percent"),
        ("failure_building", 42.891, failure_rates.get("building", 0), "percent"),
        ("failure_dense", 35.021, failure_rates.get("dense", 0), "percent"),
        ("failure_slope", 21.052, failure_rates.get("slope", 0), "percent"),
        ("failure_road", 10.760, failure_rates.get("road", 0), "percent"),
        ("failure_water", 10.738, failure_rates.get("water", 0), "percent"),
        ("failure_wetland", 9.897, failure_rates.get("wetland", 0), "percent"),
        ("failure_protected", 8.117, failure_rates.get("protected", 0), "percent"),
        ("continuity_added_after_basic", 0.0874, continuity_added, "percent"),
        ("water_stress_vs_depletion", 60, pairwise[0]["different_n"], "of 120"),
        ("water_stress_vs_drought", 120, pairwise[1]["different_n"], "of 120"),
        ("water_depletion_vs_drought", 120, pairwise[2]["different_n"], "of 120"),
        ("dry_threshold_28_windows", 46, temperature_lookup[("dry_bulb", 28)][0], "count"),
        ("dry_threshold_28_areas", 18, temperature_lookup[("dry_bulb", 28)][1], "count"),
        ("dry_threshold_30_windows", 58, temperature_lookup[("dry_bulb", 30)][0], "count"),
        ("dry_threshold_30_areas", 28, temperature_lookup[("dry_bulb", 30)][1], "count"),
        ("dry_threshold_32_windows", 14, temperature_lookup[("dry_bulb", 32)][0], "count"),
        ("dry_threshold_32_areas", 11, temperature_lookup[("dry_bulb", 32)][1], "count"),
        ("wet_threshold_19_windows", 2, temperature_lookup[("wet_bulb", 19)][0], "count"),
        ("wet_threshold_19_areas", 1, temperature_lookup[("wet_bulb", 19)][1], "count"),
        ("wet_threshold_21_windows", 2, temperature_lookup[("wet_bulb", 21)][0], "count"),
        ("wet_threshold_21_areas", 1, temperature_lookup[("wet_bulb", 21)][1], "count"),
        ("wet_threshold_23_windows", 2, temperature_lookup[("wet_bulb", 23)][0], "count"),
        ("wet_threshold_23_areas", 1, temperature_lookup[("wet_bulb", 23)][1], "count"),
        ("dry_clusters_500m", 28, clustering_lookup[("dry_bulb", 500)], "count"),
        ("dry_clusters_750m", 28, clustering_lookup[("dry_bulb", 750)], "count"),
        ("dry_clusters_1000m", 27, clustering_lookup[("dry_bulb", 1000)], "count"),
        ("wet_clusters_500m", 1, clustering_lookup[("wet_bulb", 500)], "count"),
        ("wet_clusters_750m", 1, clustering_lookup[("wet_bulb", 750)], "count"),
        ("wet_clusters_1000m", 1, clustering_lookup[("wet_bulb", 1000)], "count"),
    ]
    frame = pd.DataFrame(checks, columns=["result", "expected", "observed", "unit"])
    frame["status"] = frame.expected.eq(frame.observed).map({True: "pass", False: "fail"})
    return frame


def main():
    frame = recalculate_checks()
    frame.to_csv(DATA / "key_result_checks.csv", index=False)


if __name__ == "__main__":
    main()
