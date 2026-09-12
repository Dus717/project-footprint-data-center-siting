# Corrected contiguous-US inventory reproduction

The September 2026 descriptive inventory extension uses one Census county mask for both sources. It is separate from the frozen eight-area and Loudoun experiments. Figure/statistics input tables are under `data/derived/us_inventory_v2/`.

## Immediate aggregate audit

Run `python scripts/verify_us_inventory.py`. This checks independent county/state totals, market coverage, proximity numerators/denominators, the 360-row scenario design, and recorded precision diagnostics. Aggregate audit does not verify source coordinates or re-create unavailable raw snapshots.

## Dated snapshot rerun

Download or restore these three exact files under a local folder, for example `data/raw/us_inventory/`:

- `datacente_rs_geo_world_20260912.json`: https://datacente.rs/api/geo/world
- `peeringdb_facilities_us_20260912.json`: https://www.peeringdb.com/api/fac?country=US&limit=10000
- `cb_2025_us_county_500k.zip`: https://www2.census.gov/geo/tiger/GENZ2025/shp/cb_2025_us_county_500k.zip

The required hashes are in `inventory_summary.json`. A live API download can differ from the 12 September 2026 snapshot; it is a new inventory, not an exact rerun. We do not redistribute Datacente.rs row records because an explicit redistribution licence was not identified. Raw provider files and generated row-level coordinates are intentionally not committed. Retain source terms when downloading.

Run `python scripts/analyze_us_inventory.py --raw data/raw/us_inventory --out outputs/us_inventory`. The code never relocates points, groups only Datacente.rs coordinates, and uses the same contiguous-48-states-plus-DC mask for both sources. Record-level files produced by this command remain local.

## Precision diagnostic

Run `python scripts/audit_spatial_precision.py --metrics-root PATH_TO_RESTORED_REGIONAL_RESULTS --out outputs/precision`. The restored directory must contain the documented `window_metrics_250m/` and `screening_flags_250m/` partitions. The diagnostic checks 115/288/576 sampled-cell denominators and independently recomputes the strict 50 ha stress Pareto set on unique objective groups before counting one-cell near ties. It does not replace a frozen screening result.

The 72/4 diagnostic windows are not alternative strict Pareto sets or statistical confidence bounds. Fixed-grid zero results and topological continuity remain conditional outputs; no exhaustive-placement, minimum-width, or algorithm-superiority claim is made.

## Figure 1 regeneration

After the dated-snapshot rerun, use `python scripts/draw_us_inventory.py --derived outputs/us_inventory --counties data/raw/us_inventory/cb_2025_us_county_500k.zip --out outputs/figures`. It plots all included locations over Census county/state boundaries and exports PNG, TIFF, PDF and SVG. This requires NumPy, pandas, GeoPandas and Matplotlib. The map does not merge the two inventories or identify confirmed campuses.
