# Changelog

## 2026-09-11 - candidate handoff and data-completeness repair

- Prevented missing, nonfinite and invalid mandatory land inputs from passing baseline and scenario screening.
- Added a baseline complete-window ledger and land-retained handoff, preserving dominated and environmental-data-pending records.
- Added evidence-referenced project restrictions and fresh Pareto calculation over the remaining land-retained population.
- Added regression checks, including independent brute-force Pareto comparisons and reuse of exported ledgers.
- Preserved frozen scientific results and negative location-recovery evidence; no manuscript or published release was replaced.

## v1.1.0 - exact-building-intersection audit update

- Replaced centroid-cell building assignment results with exact polygon–footprint intersection results.
- Updated land-retention, Pareto, candidate-area and footprint-geometry audit values.
- Added temperature-threshold and clustering-distance sensitivity source tables.
- Corrected the frozen major-road source to the USGS National Transportation Dataset layers used in the analysis.
- Changed the quick audit to recalculate results directly from the included derived tables.

## v1.0.0 - submission reproducibility package

- Added frozen analysis configuration.
- Added reviewer-facing numerical audit.
- Added public source-data acquisition documentation.
- Added core spatial screening, sensitivity and validation scripts.
- Excluded manuscripts, figures, author information, credentials and raw third-party datasets.

## 2026-09-11 - manuscript review corrections

- Correct root-only manuscript ignore pattern so required derived audit tables are packageable.
- Restore the actual frozen v3 screening parameter adapter; remove dependence on an absent preprocessing module.
- Make the key-result checker read-only with respect to frozen inputs.
- Add compact Loudoun/IAD11 case records, source hashes, code references and a runnable case audit.
- Document aquatic-inventory classification sensitivity and unchanged S1 membership.
- Correct the P011 road comparison to non-comparable (1/5/2/3 across 11 comparisons), project-source ledger, and boundary provenance.
- Scope immediate reproducibility to numerical and linkage audit; full regional raw preprocessing is not a one-command release.
