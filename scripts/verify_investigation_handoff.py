#!/usr/bin/env python3
"""Executable regression checks for data completeness and candidate handoff."""
import json

import numpy as np
import pandas as pd

from postprocess_screening import flag_columns, pareto_mask
from prepare_investigation_candidates import BASELINE, efficient_mask, prepare


def example():
    return pd.DataFrame({"study_area": ["test", "test"], "window_id": ["best", "reserve"],
        "area_ha": [25., 25.], "aspect_ratio": [1, 1], "orientation": [0, 0],
        "water_fraction": [0., 0.], "wetland_fraction": [0., 0.],
        "protected_overlap": [False, False], "mean_slope_percent": [0., 0.],
        "dense_developed_fraction": [0., 0.], "building_fraction": [0., 0.],
        "major_road_crossing": [False, False], "newbuild_max_contiguous_20m_ha": [25., 25.],
        "land_conversion_fraction": [0.1, 0.2], "bws_score": [1., 1.], "heat": [3., 3.]})


def main():
    checks = []
    for column in ["water_fraction", "wetland_fraction", "mean_slope_percent", "dense_developed_fraction",
                   "building_fraction", "area_ha", "newbuild_max_contiguous_20m_ha", "protected_overlap", "major_road_crossing"]:
        frame = example().astype({column: object})
        frame.loc[0, column] = np.nan
        if column not in ["protected_overlap", "major_road_crossing"]:
            frame[column] = pd.to_numeric(frame[column])
        flags = flag_columns(frame, "newbuild", "baseline", BASELINE)
        assert not flags.newbuild_baseline_retained.iloc[0], column
        checks.append("missing_" + column)
    frame = example()
    for column, limit in [("water_fraction", .05), ("wetland_fraction", .05), ("building_fraction", .02),
                          ("dense_developed_fraction", .10), ("mean_slope_percent", 10),
                          ("newbuild_max_contiguous_20m_ha", 20)]:
        frame.loc[0, column] = limit
    assert flag_columns(frame, "newbuild", "baseline", BASELINE).newbuild_baseline_retained.all()
    checks.append("inclusive_thresholds_unchanged")
    for bad in [np.inf, -0.1, 1.1]:
        frame = example()
        frame.loc[0, "building_fraction"] = bad
        assert not flag_columns(frame, "newbuild", "baseline", BASELINE).newbuild_baseline_retained.iloc[0]
    checks.append("invalid_fractions_rejected")
    frame = example()
    frame["building_area_ha_exact"] = [1., 0.]
    ledger, _ = prepare(frame, "heat", "bws_score")
    assert not ledger.newbuild_baseline_retained.iloc[0]
    checks.append("exact_building_precedence")
    frame.loc[0, "building_area_ha_exact"] = np.nan
    ledger, _ = prepare(frame, "heat", "bws_score")
    assert not ledger.newbuild_baseline_retained.iloc[0]
    checks.append("no_fallback_from_missing_exact_building")
    frame = example()
    frame.loc[0, "bws_score"] = np.nan
    ledger, _ = prepare(frame, "heat", "bws_score")
    assert ledger.newbuild_baseline_retained.iloc[0] and ledger.comparison_status.iloc[0] == "environment_data_pending"
    checks.append("missing_water_risk_preserves_land_status")
    frame = example()
    ledger, report = prepare(frame, "heat", "bws_score")
    assert len(ledger) == 2 and report["pareto_windows"] == 1
    assert report["heat_unique_values_by_study_area"] == {"test": 1}
    checks.append("full_ledger_and_constant_climate_reported")
    constraint = pd.DataFrame({"study_area": ["test"], "window_id": ["best"],
        "project_constraint_status": ["disallowed"], "constraint_evidence": ["synthetic regression fixture"]})
    revised, _ = prepare(frame, "heat", "bws_score", constraint)
    assert revised.loc[revised.window_id.eq("reserve"), "comparison_status"].iat[0] == "pareto_priority"
    checks.append("recompute_front_after_external_exclusion")
    replayed, _ = prepare(ledger, "heat", "bws_score", constraint)
    np.testing.assert_array_equal(replayed.comparison_status, revised.comparison_status)
    checks.append("exported_ledger_can_be_reused")
    constraint["constraint_evidence"] = ""
    try:
        prepare(frame, "heat", "bws_score", constraint)
    except ValueError:
        checks.append("unsupported_constraint_rejected")
    else:
        raise AssertionError("Undocumented exclusion accepted")
    frame.loc[0, "area_ha"] = 50
    try:
        prepare(frame, "heat", "bws_score")
    except ValueError:
        checks.append("mixed_configuration_rejected")
    else:
        raise AssertionError("Mixed configuration accepted")
    rng = np.random.default_rng(20260909)
    for _ in range(50):
        values = rng.integers(0, 8, size=(150, 3)).astype(float)
        np.testing.assert_array_equal(efficient_mask(values), pareto_mask(values))
    checks.append("50_independent_pareto_checks_with_ties")
    print(json.dumps({"status": "PASS", "checks": checks, "count": len(checks)}, indent=2))


if __name__ == "__main__":
    main()
