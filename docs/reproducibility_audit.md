# Reproducibility audit

## Scope

This package is intended to let reviewers verify the paper's key numerical claims and rerun the analysis after obtaining the listed public source datasets. It deliberately excludes manuscripts, figures, author information, raw third-party data, restricted project attachments, credentials and local caches.

## Current status

- Key numerical audit: recalculated from the corrected exact-building-intersection v3 derived results.
- Building occupation: direct polygon–footprint intersection in EPSG:5070, with within-footprint union before area calculation.
- Baseline results: 984,968 common centres; retention rates 24.35%, 22.76% and 21.33%; 58 dry-bulb Pareto windows forming 28 areas; 2 wet-bulb Pareto windows forming 1 area.
- Sensitivity results: temperature-threshold and clustering-distance source tables are included under `data/derived/sensitivity/`.
- Full raw-data rerun: requires local acquisition of the sources listed in `data/README.md` and the full-data preprocessing environment; the 1.15 GB combined window-level output is not redistributed.
- Figure regeneration: scripts are included, but generated figures are not committed.
- Absolute-path scan: no machine-specific drive paths, user directories, credentials, or bearer-token values remain in the staged repository. Source-data locations are intentionally represented as repository-relative paths or documented external inputs.
- Project document source audit: `docs/project_document_sources.csv` records the P006, P008, P009 and P011 evidence ledger without redistributing the underlying documents. Rows with unresolved provenance retain an `author confirmation required` status.

## Public-release boundary

The repository contains no manuscript, figures, author-identifying metadata, permit attachments, raw third-party rasters, imagery, credentials, or local caches. The included derived tables are limited to numerical checks and compact audit summaries. Full spatial reruns require the listed public datasets and the corresponding preprocessing environment.

## Reviewer verification

Run `python scripts/verify_key_results.py`. The script recalculates manuscript checks from the included derived tables and fails if a required table is missing or a reported value is not reproduced.
