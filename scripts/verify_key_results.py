"""Verify the numerical claims reported in the manuscript from public derived tables."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DERIVED = ROOT / "data" / "derived"


def main():
    required = [
        "key_result_checks.csv",
        "common_center_area_transition_summary_v2.csv",
        "global_pareto_summary_v2.csv",
        "footprint_shape_recovery_summary_v2.csv",
        "water_risk_pairwise_120.csv",
    ]
    missing = [name for name in required if not (DERIVED / name).exists()]
    if missing:
        raise FileNotFoundError("Missing derived audit files: " + ", ".join(missing))
    checks = pd.read_csv(DERIVED / "key_result_checks.csv")
    failed = checks[checks.status.ne("pass")]
    if len(failed):
        raise AssertionError(failed.to_string(index=False))
    print("All manuscript key-result checks passed.")


if __name__ == "__main__":
    main()

