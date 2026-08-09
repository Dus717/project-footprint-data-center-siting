# Project-footprint data center siting reproducibility package

This repository contains code, frozen configuration, public-data acquisition instructions, minimal derived audit tables, and automated checks for a project-footprint spatial screening workflow for early-stage data center siting.

The repository is designed for reviewer reproducibility. It does not include manuscripts, publication figures, author information, restricted project documents, credentials, or large raw datasets.

## Reproducibility levels

1. **Audit reproduction**: verify the reported numerical results from the included minimal derived tables.
2. **Figure reproduction**: regenerate figures locally after the required public source data and derived spatial files are placed as described in `data/README.md`. Generated figures are intentionally not committed.
3. **Full spatial reproduction**: download the public source datasets, build the 250 m candidate lattice and project footprints, calculate land, climate and water indicators, run Pareto comparison, and cluster candidate areas.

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

The audit checks:

- 984,968 common candidate centres;
- land-screening retention rates of 24.49%, 22.81% and 21.33% for 10, 25 and 50 ha;
- dry-bulb candidate-area counts of 82, 72 and 29;
- wet-bulb candidate-area counts of 38, 17 and 2;
- 50 ha dry-bulb footprint classifications of 4, 19 and 6;
- water-risk study-area-set differences of 60/120, 120/120 and 120/120.

## Full workflow

The intended execution order is:

```bash
python scripts/run_newbuild_land_screening.py --config config/analysis.yml
python scripts/build_window_land_metrics_250m.py --config config/analysis.yml
python scripts/postprocess_screening.py --config config/analysis.yml
python scripts/cluster_and_shape_recovery.py --config config/analysis.yml
python scripts/run_sensitivity.py --config config/analysis.yml
python scripts/audit_window_metrics.py --config config/analysis.yml
python scripts/validate_results.py --config config/analysis.yml
```

The staged scripts are being converted from the frozen local workflow to configuration-driven paths. Until that conversion is complete, use `scripts/verify_key_results.py` for the reviewer audit and consult `docs/reproducibility_audit.md` for the status of each stage.

## Data disclosure

No raw ERA5-Land, Annual NLCD, 3DEP, PAD-US, Aqueduct, Microsoft building-footprint, TIGER/Line, NAIP or NWI files are redistributed. Reviewers obtain these datasets from the official providers listed in `data/README.md`.

No manuscript, publication figure, author identity, contact details, credentials, private attachments or local computer paths are intentionally included.

## Runtime guidance

The numerical audit requires less than 1 GB RAM and normally completes in seconds. Full spatial reproduction requires substantial disk space and memory because it processes nearly one million common candidate centres across multiple footprint and sensitivity configurations. Exact resource requirements depend on the downloaded source formats and local parallelism.

## License

Repository code is released under the MIT License. This license does not apply to third-party source datasets. Users must follow each provider's terms.

