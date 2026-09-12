# Project-footprint data center siting reproducibility package

This repository contains frozen configuration, public-data acquisition instructions, compact derived audit tables, and automated checks for a project-footprint spatial screening workflow for early-stage data center siting. The current audit release corresponds to the exact building–footprint intersection results reported in the manuscript.

The repository is designed for reviewer reproducibility. It does not include manuscripts, publication figures, author information, restricted project documents, credentials, or large raw datasets.

## Reproducibility levels

1. **Audit reproduction**: recalculate and verify the reported numerical results from the included compact derived tables.
2. **Figure reproduction**: regenerate figures locally after the required public source data and derived spatial files are placed as described in `data/README.md`. Generated figures are intentionally not committed.
3. **Spatial workflow reference**: post-processing parameters and county/IAD11 implementations are supplied. Raw-data preprocessing and restored input layouts are required; this release is not a one-command raw-data-to-figure reconstruction.

## Repository structure

- `config/`: frozen analysis parameters.
- `scripts/`: analysis, sensitivity, validation and figure-generation entry points.
- `data/README.md`: source dataset names, versions, links and expected local paths.
- `data/derived/`: minimal non-sensitive tables required for numerical review.
- `outputs/tables/`: regenerated audit outputs.
- `outputs/spatial/`: optional regenerated spatial outputs; not required for the basic audit.
- `docs/`: reproduction status, disclosure boundaries and source audits.

## Installation

```bash
conda env create -f environment.yml
conda activate data-center-siting
```

Run all commands from the repository root.

## Quick numerical audit

```bash
python scripts/verify_key_results.py
```

The audit recalculates and checks:

- 984,968 common candidate centres;
- land-screening retention rates of 24.35%, 22.76% and 21.33% for 10, 25 and 50 ha;
- dry-bulb candidate-area counts of 85, 72 and 28;
- wet-bulb candidate-area counts of 36, 17 and 1;
- 50 ha dry-bulb footprint classifications of 3 robust, 20 sensitive and 5 compact-only areas;
- water-risk study-area-set differences of 60/120, 120/120 and 120/120.

The included supplementary audit tables also report temperature-threshold sensitivity at 28/30/32 °C dry bulb and 19/21/23 °C wet bulb, and clustering-distance sensitivity at 500/750/1,000 m.

## Spatial-workflow status

The handoff extension preserves all land-retained windows, labels missing data explicitly, and recomputes Pareto priorities after documented project-specific restrictions. Run `python scripts/verify_investigation_handoff.py` for its independent regression checks. See [complete candidate handoff](docs/investigation_handoff.md) for input requirements and usage. This extension leaves the frozen audit tables unchanged.

The compact public package supports immediate numerical audit from frozen derived summaries. The included post-processing scripts document Pareto comparison, spatial clustering, sensitivity analysis, and figure generation. Exact building–footprint intersections and the complete land-screening partitions were computed in the frozen full-data workflow but are not redistributed because the combined window-level output is approximately 1.15 GB and the source datasets remain subject to provider terms.

The original regional raster/geometry preprocessing is not packaged as a complete automated entry point. The post-processing parameter adapter is self-contained; restoring its 192 metric partitions remains a separate prerequisite. A raw-data-to-spatial-output rerun requires the third-party datasets listed in `data/README.md` and reconstruction of that preprocessing environment. Consult `docs/reproducibility_audit.md` and `docs/exact_building_v3_audit.md` for the verified release boundary and corrected result ledger.

## Data disclosure

No raw ERA5-Land, Annual NLCD, 3DEP, PAD-US, Aqueduct, Microsoft building-footprint, National Transportation Dataset, NAIP or NWI files are redistributed. Reviewers obtain these datasets from the official providers listed in `data/README.md`.

No manuscript, publication figure, author identity, contact details, credentials, private attachments or local computer paths are intentionally included.

## Runtime guidance

The numerical audit requires less than 1 GB RAM and normally completes in seconds. Full spatial reproduction requires substantial disk space and memory because it processes nearly one million common candidate centres across multiple footprint and sensitivity configurations. Exact resource requirements depend on the downloaded source formats and local parallelism.

## License

Repository code is released under the MIT License. This license does not apply to third-party source datasets. Users must follow each provider's terms.

## County and retrospective case audit

Run `python scripts/verify_case_results.py` for all county row decisions, staged counts, parcel links, and compact IAD11 evidence. See [case reproduction boundary](docs/case_reproducibility.md) for the code/input layout and aquatic-inventory classification sensitivity. The case records and audit scripts accompany the manuscript review corrections; cite the corresponding repository commit for a fixed version.

## Corrected contiguous-US inventory and precision diagnostics

The descriptive inventory extension uses a common Census 2025 boundary for both sources and keeps coordinate groups distinct from facility IDs. Run `python scripts/verify_us_inventory.py` for aggregate checks. See [inventory reproduction](docs/us_inventory_reproduction.md) for dated input hashes, full filtering rules, Figure 1 regeneration, and the one-cell land-objective diagnostic. These additions preserve all frozen regional and county results.
