# Exact-building v3 manuscript audit

## Recalculation status

- Exact building intersection input: 23,728,608 windows in 192 partitions; no missing, non-finite, duplicate, or out-of-range values.
- All downstream land screens, Pareto comparisons, spatial clusters, area/geometry analyses, temperature-threshold sensitivity, and clustering-distance sensitivity were recalculated locally.
- The original manuscript DOCX was not modified during recalculation.

## Corrected headline results

### Common-centre land retention

| area_ha | common_centres_n | retained_windows_n | retention_rate_pct |
| --- | --- | --- | --- |
| 10 | 984968 | 239872 | 24.3533 |
| 25 | 984968 | 224183 | 22.7604 |
| 50 | 984968 | 210082 | 21.3288 |

### Main 50 ha configuration

| climate_scenario | water_scenario | study_area | candidate_regions_n | pareto_windows_n |
| --- | --- | --- | --- | --- |
| dry_bulb | baseline_water_depletion | Chicago | 17 | 44 |
| dry_bulb | baseline_water_depletion | Columbus | 10 | 12 |
| dry_bulb | baseline_water_depletion | Hillsboro-Portland | 3 | 4 |
| dry_bulb | baseline_water_stress | Chicago | 17 | 44 |
| dry_bulb | baseline_water_stress | Columbus | 10 | 12 |
| dry_bulb | baseline_water_stress | Hillsboro-Portland | 1 | 2 |
| dry_bulb | drought_risk | Chicago | 17 | 44 |
| dry_bulb | drought_risk | Columbus | 10 | 12 |
| dry_bulb | drought_risk | Hillsboro-Portland | 3 | 4 |
| dry_bulb | drought_risk | Phoenix | 3 | 4 |
| wet_bulb | baseline_water_depletion | Columbus | 1 | 1 |
| wet_bulb | baseline_water_depletion | Hillsboro-Portland | 3 | 4 |
| wet_bulb | baseline_water_stress | Hillsboro-Portland | 1 | 2 |
| wet_bulb | drought_risk | Hillsboro-Portland | 3 | 4 |
| wet_bulb | drought_risk | Phoenix | 3 | 4 |

### Area sensitivity

| area_ha | climate_scenario | candidate_regions_n | pareto_windows_n |
| --- | --- | --- | --- |
| 10.0000 | dry_bulb | 85 | 361 |
| 10.0000 | wet_bulb | 36 | 105 |
| 25.0000 | dry_bulb | 72 | 183 |
| 25.0000 | wet_bulb | 17 | 36 |
| 50.0000 | dry_bulb | 28 | 58 |
| 50.0000 | wet_bulb | 1 | 2 |

### Shape classification

| climate_scenario | shape_category | candidate_regions_n |
| --- | --- | --- |
| dry_bulb | aspect_or_orientation_sensitive | 20 |
| dry_bulb | compact_only | 5 |
| dry_bulb | shape_robust | 3 |
| wet_bulb | aspect_or_orientation_sensitive | 1 |

## Mandatory manuscript changes

1. **Methods and Table 3:** replace centroid-cell building assignment with exact polygon-footprint intersection in EPSG:5070. Building intersections must be unioned within each footprint before division by nominal project area to avoid double counting overlaps.
2. **Road source:** replace direct `2024 US Census TIGER/Line files` wording with the frozen USGS The National Map transportation-service layers used by the workflow (controlled-access and secondary highways; observed MTFCC S1100 and S1200).
3. **Abstract:** change the 10-to-50 ha candidate-area reduction from `65-95%` to approximately `67-97%` (dry-bulb: 85 to 28; wet-bulb: 36 to 1).
4. **Section 4.1 and Fig. 2:** update retention counts/rates and the building/continuity failure values.
5. **Section 4.2 and Fig. 3:** update dry-bulb from 55 windows/29 areas to 58/28; update wet-bulb from 3/2 to 2/1; update study-area composition to Chicago 17, Columbus 10, Hillsboro-Portland 1 under dry-bulb.
6. **Section 4.3 and Fig. 4:** retain 60/120, 120/120, 120/120 study-area-set comparisons, but update the controlled-configuration area counts. Under baseline water stress: Chicago 17, Columbus 10, Hillsboro-Portland 1. Under depletion: Chicago 17, Columbus 10, Hillsboro-Portland 3. Under drought: Chicago 17, Columbus 10, Hillsboro-Portland 3, Phoenix 3.
7. **Section 4.4 and Fig. 5:** update area counts to dry-bulb 85/72/28 and wet-bulb 36/17/1. Update shape classes to dry-bulb 3 robust, 20 sensitive, 5 compact-only (n=28); wet-bulb 1 sensitive (n=1).
8. **Section 4.4 and Fig. 6:** statuses remain unchanged for all nine illustrated footprints, but the 3:1/90-degree building fraction changes from 2.58% to 2.40% (exact value 2.39594%).
9. **Discussion and conclusion:** update all old candidate counts, reduction percentages, and shape-classification counts.
10. **Limitations:** remove the claim that clustering distance was not systematically tested. Report that 500 and 750 m produced identical counts, while 1000 m merged one dry-bulb area (28 to 27); wet-bulb remained one area. Candidate-centre lattice spacing remains configurable and was not sensitivity-tested here.
11. **Supplement:** add temperature-threshold and clustering-distance sensitivity figures and source tables. Threshold sensitivity gives dry-bulb 46/58/14 Pareto windows and 18/28/11 areas at 28/30/32 degrees C; wet-bulb remains 2 windows and 1 area at 19/21/23 degrees C.
12. **Repository:** the public repository currently needs the corrected exact-building scripts, frozen metadata, corrected derived tables, and new supplementary source data before the Data Availability claim is fully current.

## Figure impact

- Fig. 1: no numerical redraw required; confirm road-source wording in source notes if present.
- Figs. 2-5: redraw required.
- Fig. 6: update the exact building percentage label; map geometry and pass/exclude states remain valid.
- Fig. 7: no change from the exact-building correction.
- New supplementary figures: temperature-threshold sensitivity and clustering-distance sensitivity are ready in the local corrected-results bundle.
