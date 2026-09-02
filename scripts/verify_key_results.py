"""Recalculate and verify manuscript claims from the public derived tables."""
from pathlib import Path

from build_public_audit_tables import recalculate_checks

ROOT = Path(__file__).resolve().parents[1]
DERIVED = ROOT / "data" / "derived"


def main():
    required = [
        "common_center_area_transition_summary_v2.csv",
        "candidate_region_summary_v2.csv",
        "global_pareto_summary_v2.csv",
        "footprint_shape_recovery_summary_v2.csv",
        "manuscript_audit/baseline_independent_failures_v3.csv",
        "sensitivity/temperature_threshold/temperature_threshold_summary_v1.csv",
        "sensitivity/clustering_distance/clustering_distance_summary_v1.csv",
    ]
    missing = [name for name in required if not (DERIVED / name).exists()]
    if missing:
        raise FileNotFoundError("Missing derived audit files: " + ", ".join(missing))
    checks = recalculate_checks()
    failed = checks[checks.status.ne("pass")]
    if len(failed):
        raise AssertionError(failed.to_string(index=False))
    checks.to_csv(DERIVED / "key_result_checks.csv", index=False)
    print("All manuscript key-result checks passed.")


if __name__ == "__main__":
    main()
