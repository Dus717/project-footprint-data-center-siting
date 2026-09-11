#!/usr/bin/env python3
"""Preserve screened windows and recompute priorities after documented project checks."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from postprocess_screening import flag_columns


BASELINE = {"water": 0.05, "wetland": 0.05, "slope": 10, "dense": 0.10,
            "building": 0.02, "continuity": 0.80}
KEYS = ["study_area", "window_id"]


def efficient_mask(values: np.ndarray) -> np.ndarray:
    """Exact three-objective minimization, preserving all identical objective ties."""
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or values.shape[1] != 3 or not np.isfinite(values).all():
        raise ValueError("Expected three finite objectives per window")
    if not len(values):
        return np.zeros(0, dtype=bool)
    triples, inverse = np.unique(values, axis=0, return_inverse=True)
    water_levels = np.unique(triples[:, 1])
    tree = np.full(len(water_levels) + 1, np.inf)
    kept = np.zeros(len(triples), dtype=bool)
    for position, (_, water, land) in enumerate(triples):
        rank = int(np.searchsorted(water_levels, water)) + 1
        cursor = rank
        best_land = np.inf
        while cursor:
            best_land = min(best_land, tree[cursor])
            cursor -= cursor & -cursor
        kept[position] = best_land > land
        cursor = rank
        while cursor < len(tree):
            tree[cursor] = min(tree[cursor], land)
            cursor += cursor & -cursor
    return kept[inverse]


def prepare(frame: pd.DataFrame, heat: str, water: str,
            constraints: pd.DataFrame | None = None) -> tuple[pd.DataFrame, dict]:
    result = frame.copy().reset_index(drop=True)
    result = result.drop(columns=[column for column in result if column.startswith("newbuild_baseline_")])
    configuration = ["area_ha", "aspect_ratio", "orientation"]
    if result.empty or result[configuration].isna().any().any() or len(result[configuration].drop_duplicates()) != 1:
        raise ValueError("Supply exactly one nonempty area/shape configuration")
    if result[KEYS].isna().any().any() or result.duplicated(KEYS).any():
        raise ValueError("Window keys must be complete and unique")
    if "building_area_ha_exact" in result:
        result["building_fraction"] = result.building_area_ha_exact / result.area_ha
        result["building_metric_source"] = "exact_intersection_area"
    elif "building_fraction_exact" in result:
        result["building_fraction"] = result.building_fraction_exact
        result["building_metric_source"] = "exact_intersection_fraction"
    else:
        result["building_metric_source"] = "supplied_fraction_requires_source_audit"
    flags = flag_columns(result, "newbuild", "baseline", BASELINE)
    result = pd.concat([result, flags], axis=1)
    result["land_cover_composition_proxy"] = result.land_conversion_fraction
    failed = [column for column in flags if "_fail_" in column]
    result["land_failure_reasons"] = [";".join(column.removeprefix("newbuild_baseline_fail_")
        for column, value in zip(failed, row) if pd.notna(value) and bool(value))
        for row in flags[failed].itertuples(index=False, name=None)]
    result["project_constraint_status"] = "unknown"
    result["constraint_evidence"] = ""
    if constraints is not None:
        required = KEYS + ["project_constraint_status", "constraint_evidence"]
        checks = constraints[required].copy()
        if checks[KEYS].isna().any().any() or checks.duplicated(KEYS).any():
            raise ValueError("Constraint keys must be complete and unique")
        if not checks.project_constraint_status.isin(["allowed", "disallowed", "unknown"]).all():
            raise ValueError("Constraint status must be allowed, disallowed or unknown")
        documented = checks.constraint_evidence.fillna("").astype(str).str.strip().ne("")
        if ((checks.project_constraint_status != "unknown") & ~documented).any():
            raise ValueError("Decisive project checks require an evidence reference")
        known = checks.merge(result[KEYS], on=KEYS, how="left", indicator=True)
        if known._merge.ne("both").any():
            raise ValueError("Constraint file contains windows outside the supplied comparison set")
        result = result.drop(columns=required[2:]).merge(checks, on=KEYS, how="left", validate="one_to_one")
        result["project_constraint_status"] = result.project_constraint_status.fillna("unknown")
        result["constraint_evidence"] = result.constraint_evidence.fillna("")
    objectives = [heat, water, "land_cover_composition_proxy"]
    finite = np.isfinite(result[objectives]).all(axis=1)
    valid = finite & result[heat].ge(0) & result[water].between(0, 5) & result.land_cover_composition_proxy.between(0, 1)
    result["environment_data_complete"] = valid
    retained = result.newbuild_baseline_retained
    admitted = result.project_constraint_status.ne("disallowed")
    comparable = retained & admitted & valid
    result["comparison_status"] = "land_not_retained"
    result.loc[retained, "comparison_status"] = "environment_data_pending"
    result.loc[retained & ~admitted, "comparison_status"] = "project_constraint_excluded"
    result.loc[comparable, "comparison_status"] = "land_retained_dominated"
    selected = result.loc[comparable].index[efficient_mask(result.loc[comparable, objectives].to_numpy())]
    result.loc[selected, "comparison_status"] = "pareto_priority"
    result["heat_metric"] = heat
    result["water_metric"] = water
    report = {"input_windows": len(result), "land_retained": int(retained.sum()),
              "comparison_windows": int(comparable.sum()), "pareto_windows": len(selected),
              "status_counts": result.comparison_status.value_counts().to_dict(),
              "project_constraint_counts": result.project_constraint_status.value_counts().to_dict(),
              "heat_unique_values_by_study_area": result.loc[comparable].groupby("study_area")[heat].nunique().to_dict(),
              "configuration": result[configuration].iloc[0].to_dict(),
              "profile": "newbuild_baseline", "thresholds": BASELINE,
              "objectives_minimized": objectives,
              "scope": "Relative environmental priority; unknown project constraints remain pending",
              "land_proxy_definition": "One minus NLCD developed/barren share; a cover-composition proxy"}
    return result, report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--heat", required=True)
    parser.add_argument("--water", choices=["bws_score", "bwd_score", "drr_score"], required=True)
    parser.add_argument("--constraints", type=Path)
    arguments = parser.parse_args()
    frame = pd.read_parquet(arguments.input) if arguments.input.suffix == ".parquet" else pd.read_csv(arguments.input)
    constraints = pd.read_csv(arguments.constraints) if arguments.constraints else None
    ledger, report = prepare(frame, arguments.heat, arguments.water, constraints)
    arguments.output.mkdir(parents=True, exist_ok=False)
    ledger.to_csv(arguments.output / "all_window_ledger.csv.gz", index=False)
    ledger.loc[ledger.newbuild_baseline_retained].to_csv(arguments.output / "land_retained_handoff.csv.gz", index=False)
    ledger.loc[ledger.comparison_status.eq("pareto_priority")].to_csv(arguments.output / "pareto_priorities.csv", index=False)
    digest = hashlib.sha256()
    with arguments.input.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    report["input_sha256"] = digest.hexdigest()
    report["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    report["screening_code_sha256"] = hashlib.sha256(Path(__file__).with_name("postprocess_screening.py").read_bytes()).hexdigest()
    if arguments.constraints:
        report["constraints_sha256"] = hashlib.sha256(arguments.constraints.read_bytes()).hexdigest()
    (arguments.output / "audit.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
