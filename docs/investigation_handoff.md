# Complete candidate handoff and project-stage recomputation

The handoff extension retains the full land-screened comparison population alongside its Pareto priority subset. It applies to one fixed area/shape configuration under the existing new-build baseline thresholds. It does not change the frozen scientific objectives or introduce an exclusion based on a known project's location.

## Outputs

- `all_window_ledger.csv.gz`: input windows, indicators, land-screening flags, explicit data failures, project-check status and environmental comparison status.
- `land_retained_handoff.csv.gz`: every window passing the land rules, including environmentally dominated windows and records awaiting environmental data.
- `pareto_priorities.csv`: nondominated windows under the selected objectives and supplied project restrictions.
- `audit.json`: input and code hashes, configuration, thresholds, counts and the number of distinct climate values in each study area.

The land-retained handoff is the input for subsequent investigations. Pareto membership identifies a relative environmental priority within that population. A dominated window remains available for reconsideration when verified constraints remove alternatives. If climate is constant within a study area, the audit reports one unique value; climate contributes no within-area discrimination.

## Run

```bash
python scripts/prepare_investigation_candidates.py \
  --input path/to/single_configuration.parquet \
  --output outputs/handoff_baseline \
  --heat db_degree_hours_30 --water bws_score

python scripts/verify_investigation_handoff.py
```

Input uses the window metric schema of the frozen workflow, including `study_area`, `window_id`, `area_ha`, `aspect_ratio`, `orientation`, land fractions, Boolean restriction flags, `newbuild_max_contiguous_20m_ha`, and climate/water indicators. Coordinate fields, if supplied, are preserved. Mixed configurations and duplicate window keys fail explicitly. This baseline entry point does not replace the strict, relaxed or brownfield scenario runner.

When supplied, `building_area_ha_exact / area_ha` takes precedence over the generic building fraction; `building_fraction_exact` is the next source. A missing exact value remains a data failure. Otherwise the supplied fraction is used and its provenance is flagged for source audit. The frozen workflow uses exact geometric intersection.

## Add verified project constraints

Provide a CSV with `study_area`, `window_id`, `project_constraint_status`, and `constraint_evidence`. Status is `allowed`, `disallowed` or `unknown`. Both decisive statuses require a source reference. `allowed` means allowed by the checks recorded in that file, not comprehensively permitted for construction. Missing checks remain `unknown` and stay in the provisional environmental comparison. Combine multiple applicable checks before supplying this per-window status.

```bash
python scripts/prepare_investigation_candidates.py \
  --input outputs/handoff_baseline/land_retained_handoff.csv.gz \
  --constraints path/to/documented_project_checks.csv \
  --output outputs/handoff_after_project_checks \
  --heat db_degree_hours_30 --water bws_score
```

Always recompute from the complete land-retained handoff, rather than filtering the old Pareto file. If evidence or an indicator is corrected for a previously land-excluded window, rerun from the all-window ledger or corrected metric input. Fresh output directories prevent accidental overwriting. The default CLI does not publish results or modify manuscript files.

## Data completeness and interpretation

Missing, nonfinite or invalid required land inputs cannot pass screening. Missing environmental objectives are labeled `environment_data_pending` while retaining their land-screening status. Existing inclusive threshold comparisons are unchanged.

The existing `land_conversion_fraction` is preserved for compatibility and exposed as `land_cover_composition_proxy`. Its formula is one minus the NLCD developed/barren share. NLCD developed open space includes lawns and parks; low-intensity development includes residential land. A zero proxy value therefore describes a cover composition, not zero engineering conversion costs or verified vacant land. Category definitions: [MRLC Annual NLCD legend](https://www.mrlc.gov/data/legends/annual-nlcd-land-cover-legend).

## Validation boundary

Regression tests check missing inputs, threshold boundaries, exact-building precedence, tie-preserving Pareto calculations and recomputation following documented constraints. The external-exclusion example is a synthetic software regression, not empirical evidence of a site's grid or ownership conditions.

Preserving a known site's land-retained window in this handoff does not establish successful final Pareto location recovery. Negative location-recovery cases must remain reported. Any revised scientific objective requires independent justification and subsequent evaluation, rather than tuning to obtain a favorable case result.
