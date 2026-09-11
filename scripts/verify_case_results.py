"""Read-only numerical and relational audits of the public case tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data/derived/cases';L=D/'loudoun'
def main():
 summary=json.loads((L/'summary.json').read_text())
 links=pd.read_csv(L/'window_combination_links.csv');parcels=pd.read_csv(L/'window_parcel_summary.csv')
 combos=pd.read_csv(L/'candidate_parcel_combinations.csv',dtype={'pins':str})
 utility=pd.read_csv(L/'utility_scenario_candidates.csv');counts=pd.read_csv(L/'utility_scenario_counts.csv')
 assert combos.combination_id.is_unique
 assert not combos.land_use.fillna('').str.split('|').map(lambda x:'COM_AIRPORT' in x).any()
 assert (combos.pins.str.split('|').str.len()==combos.parcel_count).all()
 good=links[links.combination_status.eq('candidate')]
 assert set(good.combination_id)==set(combos.combination_id)
 assert good.coverage_gap_m2.le(1).all()
 for area in [10,25,50]:
  df=pd.read_csv(L/f'window_decisions_{area}ha.csv');sm=summary['areas'][str(area)]
  assert df.window_id.is_unique and len(df)==sm['county_windows']
  n=df[df.regional_retained];assert len(n)==sm['regional_retained']
  mask=(n.water_fraction.le(.05)&n.wetland_fraction.le(.05)&n.building_fraction.le(.02)&(n.protected_fraction*area*10000).le(.01)&~n.road_crossing.astype(bool)&~n.protected_geometry_uncertain.astype(bool)&n.mean_slope_percent.le(10)&n.slope_valid_fraction.eq(1)&n.vector_contiguous_fraction.ge(.8))
  assert np.array_equal(mask.to_numpy(),n.screen_status.eq('spatial_pass').to_numpy())
  passed=set(n.loc[mask,'window_id']);assert len(passed)==sm['spatial_pass']
  p=parcels[parcels.area_ha.eq(area)];assert set(p.window_id)==passed
  for row in p.itertuples():assert row.candidate_combinations==len(good[good.window_id.eq(row.window_id)])
  g=good[good.area_ha.eq(area)];assert g.window_id.nunique()==sm['parcel_covered_windows'];assert g.combination_id.nunique()==sm['unique_combinations']
  base=utility[utility.area_ha.eq(area)&utility.scenario.eq('S0_spatial_base')];assert set(base.window_id)==set(g.window_id)
  mapped=utility[utility.area_ha.eq(area)&utility.scenario.eq('S1_mapped_water')]
  assert set(mapped.window_id)==set(base.loc[base.water_service_fraction.ge(1-1e-7),'window_id'])
  for r in counts[counts.area_ha.eq(area)].itertuples():
   u=utility[utility.area_ha.eq(area)&utility.scenario.eq(r.scenario)]
   assert u.window_id.is_unique and len(u)==r.candidate_windows
   assert good[good.window_id.isin(u.window_id)].combination_id.nunique()==r.unique_combinations
 i=json.loads((D/'iad11/iad11_position_recovery_summary.json').read_text());hits=pd.read_csv(D/'iad11/project_overlap_windows.csv')
 assert i['candidate_windows']==20716 and i['land_screen_retained_windows']==8672
 assert round(100*i['land_screen_retained_windows']/i['candidate_windows'],2)==41.86
 hits=hits[hits.land_screen_retained & hits.distance_to_project_centroid_m.le(1000) & hits.project_coverage_fraction.ge(.5)]
 assert len(hits)==i['primary_recovery_hits']==1
 assert abs(hits.project_coverage_fraction.max()-i['maximum_retained_project_coverage_fraction'])<1e-9
 sensitivity=json.loads((L/'nwi_classification_staged_summary.json').read_text())
 for r in sensitivity['results']:
  if r['scenario']=='baseline':assert r['S0_windows']==summary['areas'][str(r['area_ha'])]['parcel_covered_windows']
  assert r['S1_windows']=={10:22,25:2,50:0}[r['area_ha']]
 comparison=pd.read_csv(D/'projects/comparison_corrected_v4.csv')
 assert len(comparison)==11
 assert comparison.comparison_category.value_counts().to_dict()=={'方向一致但数值口径不同':5,'数据或年份不足，无法判断':3,'项目文件确认但框架未识别':2,'一致识别':1}
 print('PASS: 62,076 county window records, 26,925 county gate decisions, parcel/utility links, IAD11 summary and 11 project comparisons. Geometry replay requires source datasets.')
if __name__=='__main__':main()
