"""Finalize source-status-specific spatial proxies before independent result verification."""
from pathlib import Path
import json,hashlib
import pandas as pd
import geopandas as gp
import shapely as s
import numpy as np

OUT=Path(__file__).resolve().parent;RAW=OUT.parent/'acquisition_20260909/raw'
def paths(d):return sorted(d.glob('page_*.geojson')) or [d/'data.geojson']
def load(d):
    frames=[gp.read_file(p,engine='pyogrio').to_crs(5070) for p in paths(d)]
    df=gp.GeoDataFrame(pd.concat(frames,ignore_index=True),crs=5070);df.geometry=s.make_valid(df.geometry.values)
    return df
power=load(RAW/'loudoun_major_power_lines');service=load(RAW/'water_service_areas');pressure=load(RAW/'water_pressure_zones');sewer=load(RAW/'sewersheds')
deq=load(RAW/'virginia_deq_power_transmission_lines')
state={str(k):d for k,d in power.groupby('MA_STATUS')}
zones={
 'water_service_fraction':service.loc[service.ServiceType.isin(['W','Both'])],
 'sewer_service_fraction':service.loc[service.ServiceType.isin(['WW','Both'])],
 'central_water_service_fraction':service.loc[service.ServiceType.isin(['W','Both'])&service.CommunitySystem.eq(0)],
 'not_served_by_loudoun_water_fraction':service.loc[service.CommunitySystem.eq(-1)],
 'unclassified_service_fraction':service.loc[~service.ServiceType.isin(['W','WW','Both'])&~service.CommunitySystem.eq(-1)]}
unions={k:s.union_all(d.geometry.values) for k,d in zones.items()}
def enrich(row,g):
    if 'service_fraction' in row:row['unclassified_service_layer_fraction']=row['service_fraction']
    for k,u in unions.items():row[k]=u.intersection(g).area/g.area
    row['service_fraction']=row['water_service_fraction']
    row['service_area_scope']='ServiceType W/Both only; excludes WW-only and NOT Served by LW; no capacity assertion'
    row['water_service_status']='mapped_water_service_coverage' if row['water_service_fraction']>=1-1e-7 else 'partial_or_outside_mapped_water_service'
    row['pressure_zone_labels']='|'.join(sorted(pressure.loc[pressure.intersects(g),'PressZone'].dropna().astype(str).unique()))
    row['sewershed_labels']='|'.join(sorted(sewer.loc[sewer.intersects(g),'MajorName'].dropna().astype(str).unique()))
    row['distance_power_all_status_m']=row.get('distance_power_m')
    row['distance_power_scope']='All county line statuses; see separate Built and Approved columns'
    for status,d in state.items():
        distances=s.distance(d.geometry.values,g);idx=int(np.argmin(distances));feat=d.iloc[idx]
        row['distance_power_'+status.lower()+'_m']=float(distances[idx]);row['nearest_power_'+status.lower()+'_objectid']=int(feat.OBJECTID)
        row['nearest_power_'+status.lower()+'_voltage_kv']=feat.MA_VOLTAGE
    row['connection_status']='unknown_request_required';row['network_distance_m']=None
    distances=s.distance(deq.geometry.values,g);idx=int(np.argmin(distances));feat=deq.iloc[idx]
    row['distance_deq_power_m']=float(distances[idx]);owner=feat.get('OWNER')
    row['nearest_deq_power_owner_record']=str(owner) if pd.notna(owner) else 'not_recorded'
    row['nearest_deq_power_voltage_record']=feat.get('VOLTAGE');row['nearest_deq_power_id']=str(feat.get('ID'))
    row['deq_power_scope']='Separate Virginia DEQ/HIFLD snapshot (source stated 2022-06-14); nearest feature owner is not assigned to County lines or treated as service-provider confirmation'
    return row
for area in [50,25,10]:
    p=OUT/f'window_results_{area}ha.csv';df=pd.read_csv(p,float_precision='round_trip')
    geos=gp.read_file(OUT/'loudoun_validation.gpkg',layer=f'windows_{area}ha',engine='pyogrio').set_index('record_id')
    rows=[enrich(r,geos.loc[r['window_id']].geometry) if r['screen_status']=='spatial_pass' else r for r in df.to_dict('records')]
    pd.DataFrame(rows).to_csv(p,index=False)
p=OUT/'candidate_parcel_combinations.csv';df=pd.read_csv(p,dtype={'pins':str},float_precision='round_trip')
geos=gp.read_file(OUT/'loudoun_validation.gpkg',layer='candidate_combinations',engine='pyogrio').set_index('record_id')
if len(df):pd.DataFrame([enrich(r,geos.loc[r['combination_id']].geometry) for r in df.to_dict('records')]).to_csv(p,index=False)
summary={}
allrows=pd.concat([pd.read_csv(OUT/f'window_results_{a}ha.csv',float_precision='round_trip') for a in [50,25,10]],ignore_index=True)
for area in [50,25,10]:
    d=allrows.loc[allrows.area_ha.eq(area)&allrows.get('candidate_combination_count',pd.Series(0,index=allrows.index)).fillna(0).gt(0)]
    summary[str(area)]={'covered_candidate_windows':len(d),'mapped_water_full_coverage':int(d.get('water_service_fraction',pd.Series(dtype=float)).ge(1-1e-7).sum()),
                       'mapped_central_water_full_coverage':int(d.get('central_water_service_fraction',pd.Series(dtype=float)).ge(1-1e-7).sum()),
                       'mapped_reclaimed_full_coverage':int(d.get('reclaimed_service_fraction',pd.Series(dtype=float)).ge(1-1e-7).sum())}
(OUT/'utility_scenario_summary.json').write_text(json.dumps({'areas':summary,'power_status_counts':power.MA_STATUS.value_counts().to_dict(),
    'service_type_counts':service.ServiceType.fillna('missing').value_counts().to_dict(),'capacity_status':'unknown_request_required'},indent=2)+'\n')
print(json.dumps(summary,indent=2))
rules=json.loads((OUT/'utility_scenarios.json').read_text());membership=[];counts=[]
links=pd.read_csv(OUT/'window_combination_links.csv')
covered=allrows.loc[allrows.get('candidate_combination_count',pd.Series(0,index=allrows.index)).fillna(0).gt(0)]
for name,columns in rules['scenarios'].items():
    for area in [50,25,10]:
        d=covered.loc[covered.area_ha.eq(area)]
        for col in columns:d=d.loc[d[col].ge(rules['full_footprint_coverage_fraction_min'])]
        combos=links.loc[links.window_id.isin(d.window_id)&links.combination_status.eq('candidate'),'combination_id']
        counts.append({'scenario':name,'area_ha':area,'candidate_windows':len(d),'unique_combinations':combos.nunique()})
        for r in d.to_dict('records'):
            membership.append({'scenario':name,**{k:r[k] for k in ['window_id','area_ha','water_service_fraction','sewer_service_fraction','central_water_service_fraction','reclaimed_service_fraction','distance_power_built_m','distance_power_approved_m','distance_substation_m','distance_reclaimed_pipe_m','pressure_zone_labels','sewershed_labels']},'capacity_status':'unknown_request_required'})
pd.DataFrame(membership).to_csv(OUT/'utility_scenario_candidates.csv',index=False)
pd.DataFrame(counts).to_csv(OUT/'utility_scenario_counts.csv',index=False)
hashes={}
for p in paths(RAW/'virginia_deq_power_transmission_lines'):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    hashes[str(p)]=h.hexdigest()
(OUT/'utility_supplement_source_hashes.json').write_text(json.dumps(hashes,indent=2))
