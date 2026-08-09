# Reproducibility audit

## Scope

This package is intended to let reviewers verify the paper's key numerical claims and rerun the analysis after obtaining the listed public source datasets. It deliberately excludes manuscripts, figures, author information, raw third-party data, restricted project attachments, credentials and local caches.

## Current status

- Key numerical audit: prepared from the frozen 250 m derived results.
- Full raw-data rerun: requires local acquisition of the sources listed in `data/README.md`.
- Figure regeneration: scripts are included, but generated figures are not committed.
- Absolute-path scan: no machine-specific drive paths, user directories, credentials, or bearer-token values remain in the staged repository. Source-data locations are intentionally represented as repository-relative paths or documented external inputs.
- Project document source audit: `docs/project_document_sources.csv` records the P006, P008, P009 and P011 evidence ledger without redistributing the underlying documents. Rows with unresolved provenance retain an `author confirmation required` status.

## Public-release boundary

The repository contains no manuscript, figures, author-identifying metadata, permit attachments, raw third-party rasters, imagery, credentials, or local caches. The included derived tables are limited to numerical checks and compact audit summaries. Full spatial reruns require reviewers to obtain the listed public datasets under their own provider terms.

## Reviewer verification

Run `python scripts/verify_key_results.py`. The audit is designed to fail if a required derived table is missing or if any manuscript check does not pass.
