"""Audit that COM_AIRPORT was applied as a hard parcel-combination exclusion."""
from pathlib import Path
import csv,json,datetime

OUT=Path(__file__).resolve().parent
OLD=OUT.parent/'qgis_validation_v3'
def rows(name,base=OUT):
    with open(base/name,encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
old=rows('candidate_parcel_combinations.csv',OLD)
new=rows('candidate_parcel_combinations.csv')
links=rows('window_combination_links.csv')
old_airport={r['combination_id'] for r in old if 'COM_AIRPORT' in r.get('land_use','').split('|')}
excluded_links=[r for r in links if r['combination_status']=='airport_land_use_excluded']
excluded_combos={r['combination_id'] for r in excluded_links}
excluded_windows={r['window_id'] for r in excluded_links}
candidate_links=[r for r in links if r['combination_status']=='candidate']
candidate_combos={r['combination_id'] for r in candidate_links}
assert old_airport==excluded_combos,(old_airport,excluded_combos)
assert not ({r['combination_id'] for r in new} & old_airport)
assert not (candidate_combos & old_airport)
assert len(old_airport)==3 and len(excluded_windows)==35
report={'status':'PASS','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'rule':'COM_AIRPORT in LU_USE excludes a complete connected parcel combination.',
        'old_airport_combinations':len(old_airport),'airport_excluded_links':len(excluded_links),
        'airport_excluded_windows':len(excluded_windows),'new_candidate_combinations':len(new),
        'new_candidate_windows':len({r['window_id'] for r in candidate_links}),'candidate_combos_with_airport_land_use':0,
        'retention_policy':'A footprint is retained only if at least one complete connected parcel combination remains after the exclusion.',
        'scope':'Only parcel-combination eligibility changed; regional and county spatial window metrics were not recomputed.'}
(OUT/'airport_exclusion_audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,ensure_ascii=False),flush=True)
