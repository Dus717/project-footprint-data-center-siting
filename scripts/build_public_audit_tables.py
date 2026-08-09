"""Build compact reviewer-audit tables from the frozen derived result tables."""
from itertools import product
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "derived"


def main():
    transitions = pd.read_csv(DATA / "common_center_area_transition_summary_v2.csv")
    regions = pd.read_csv(DATA / "candidate_region_summary_v2.csv")
    shapes = pd.read_csv(DATA / "footprint_shape_recovery_summary_v2.csv")
    pareto = pd.read_csv(DATA / "global_pareto_summary_v2.csv")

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
    retention = {
        area: round(
            100 * base_transitions.loc[
                base_transitions.transition.str.split("->").str[index].eq("1"),
                "common_centers_n",
            ].sum() / common_centres,
            2,
        )
        for index, area in enumerate((10, 25, 50))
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

    # Expected manuscript values are checked against values recomputed from the
    # included frozen derived tables.
    checks = [
        ("common_candidate_centres", 984968, common_centres, "count"),
        ("retention_rate_10ha", 24.49, retention[10], "percent"),
        ("retention_rate_25ha", 22.81, retention[25], "percent"),
        ("retention_rate_50ha", 21.33, retention[50], "percent"),
        ("dry_candidate_areas_10ha", 82, region_counts.get(("dry_bulb", 10), 0), "count"),
        ("dry_candidate_areas_25ha", 72, region_counts.get(("dry_bulb", 25), 0), "count"),
        ("dry_candidate_areas_50ha", 29, region_counts.get(("dry_bulb", 50), 0), "count"),
        ("wet_candidate_areas_10ha", 38, region_counts.get(("wet_bulb", 10), 0), "count"),
        ("wet_candidate_areas_25ha", 17, region_counts.get(("wet_bulb", 25), 0), "count"),
        ("wet_candidate_areas_50ha", 2, region_counts.get(("wet_bulb", 50), 0), "count"),
        ("shape_robust_50ha_dry", 4, shape_counts.get("shape_robust", 0), "count"),
        ("shape_sensitive_50ha_dry", 19, shape_counts.get("aspect_or_orientation_sensitive", 0), "count"),
        ("compact_only_50ha_dry", 6, shape_counts.get("compact_only", 0), "count"),
        ("water_stress_vs_depletion", 60, pairwise[0]["different_n"], "of 120"),
        ("water_stress_vs_drought", 120, pairwise[1]["different_n"], "of 120"),
        ("water_depletion_vs_drought", 120, pairwise[2]["different_n"], "of 120"),
    ]
    frame = pd.DataFrame(checks, columns=["result", "expected", "observed", "unit"])
    frame["status"] = frame.expected.eq(frame.observed).map({True: "pass", False: "fail"})
    frame.to_csv(DATA / "key_result_checks.csv", index=False)


if __name__ == "__main__":
    main()
