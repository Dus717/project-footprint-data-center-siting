"""Independent Shapely/PROJ verification of QGIS outputs; no production helper imports."""
from pathlib import Path
import json, hashlib, math, collections, time
import numpy as np
import pandas as pd
import geopandas as gp
import shapely as s
import pyogrio
import rasterio

OUT=Path(__file__).resolve().parent;BASE=OUT.parent
RAW=BASE/'acquisition_20260909/raw';RETRY=BASE/'acquisition_20260909_retry/raw';REC=BASE/'acquisition_20260910_reconnect/raw'
EPS=.01;errors=[];tests=[];samples=[];START=time.time()
def check(ok,msg):
    tests.append(msg)
    if not ok:errors.append(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def paths(d):return sorted(d.glob('page_*.geojson')) or [d/'data.geojson']
def load(files,predicate=None):
    frames=[]
    for p in files:
        d=gp.read_file(p,engine='pyogrio')
        # Joined ArcGIS layers can expose multiple qualified fields with one leaf
        # name. Keep every field, assigning the first leaf as production val() does.
        names=[]
        for i,c in enumerate(d.columns):
            leaf=c.split('.')[-1];name=leaf if leaf not in names else c
            if name in names:name=c+'__'+str(i)
            names.append(name)
        d.columns=names
        if predicate:d=d.loc[predicate(d)]
        d=d.to_crs(5070);d.geometry=s.make_valid(d.geometry.values);frames.append(d)
    return gp.GeoDataFrame(pd.concat(frames,ignore_index=True),crs=5070)
class Index:
    def __init__(self,df):self.df=df;self.geoms=df.geometry.values;self.tree=s.STRtree(self.geoms)
    def clip(self,g):
        ids=self.tree.query(g,predicate='intersects')
        return s.union_all(s.intersection(self.geoms[ids],g))
def maxpart(g):
    if g.is_empty:return 0
    if g.geom_type=='Polygon':return g.area
    return max([maxpart(x) for x in getattr(g,'geoms',[])] or [0])
def compare(a,b,label,tol=1e-7):
    check(a is not None and b is not None and math.isfinite(float(a)) and math.isfinite(float(b)) and abs(float(a)-float(b))<=tol,label)

summary=json.loads((OUT/'summary.json').read_text()); frames=[]
for area in [50,25,10]:
    d=pd.read_csv(OUT/f'window_results_{area}ha.csv',float_precision='round_trip',low_memory=False);frames.append(d)
    check(not d.window_id.duplicated().any(),f'{area}: unique window IDs')
    check(len(d)==summary['areas'][str(area)]['county_windows'],f'{area}: window count')
    reg=pd.read_csv(OUT/f'regional_{area}ha.csv',float_precision='round_trip').set_index('window_id').loc[d.window_id].reset_index()
    mask=(reg.water_fraction.le(.05)&reg.wetland_fraction.le(.05)&reg.mean_slope_percent.le(10)&reg.dense_developed_fraction.le(.1)&
          (reg.building_area_ha_exact/area).le(.02)&~reg.protected_overlap&~reg.major_road_crossing&(reg.newbuild_max_contiguous_20m_ha/area).ge(.8))
    check(np.array_equal(mask.to_numpy(),d.regional_retained.to_numpy()),f'{area}: independent regional gate all windows')
    n=d.loc[d.regional_retained].copy()
    for col in ['water_fraction','wetland_fraction','building_fraction','protected_fraction','vector_contiguous_fraction']:
        check(n[col].between(0,1+1e-7).all(),f'{area}: valid fraction range '+col)
    calc=(n.water_fraction.le(.05)&n.wetland_fraction.le(.05)&n.building_fraction.le(.02)&(n.protected_fraction*area*10000).le(EPS)&
          ~n.road_crossing.astype(bool)&~n.protected_geometry_uncertain.astype(bool)&n.mean_slope_percent.le(10)&n.slope_valid_fraction.eq(1)&n.vector_contiguous_fraction.ge(.8))
    check(np.array_equal(calc.to_numpy(),n.screen_status.eq('spatial_pass').to_numpy()),f'{area}: county gate all evaluated windows')
    check(d.capacity_status.eq('unknown_request_required').all(),f'{area}: capacity unknown')
    geo=gp.read_file(OUT/'loudoun_validation.gpkg',layer=f'windows_{area}ha',engine='pyogrio').set_index('record_id')
    check(len(geo)==len(d) and geo.geometry.is_valid.all() and not geo.geometry.is_empty.any(),f'{area}: GPKG count and valid geometry')
    check(np.allclose(geo.geometry.area.to_numpy(),area*10000,rtol=0,atol=1e-4),f'{area}: full footprint areas')
    # Predeclared deterministic stratification; all candidates plus rejected and near-threshold windows.
    selected=set(n.loc[n.screen_status.eq('spatial_pass'),'window_id'])
    fail=n.loc[n.screen_status.eq('county_fail')].sort_values('window_id')
    if len(fail):selected.update(fail.iloc[np.linspace(0,len(fail)-1,min(30,len(fail)),dtype=int)].window_id)
    for col,threshold in [('wetland_fraction',.05),('building_fraction',.02),('vector_contiguous_fraction',.8)]:
        selected.update(n.loc[(n[col]-threshold).abs().sort_values().head(5).index,'window_id'])
    for _,r in n.loc[n.window_id.isin(selected)].iterrows():samples.append((r.to_dict(),geo.loc[r.window_id].geometry))
df=pd.concat(frames,ignore_index=True)
print('row verification finished; independent geometry samples',len(samples),flush=True)

county=load(paths(RAW/'loudoun_county_boundary')).geometry.union_all()
s.prepare(county)
for area in [50,25,10]:
    geo=gp.read_file(OUT/'loudoun_validation.gpkg',layer=f'windows_{area}ha',engine='pyogrio')
    check(bool(s.covers(county,geo.geometry.values).all()),f'{area}: county contains complete footprints')
    # Count county-contained windows over the whole infinite inherited lattice bbox.
    d=df.loc[df.area_ha.eq(area)];xbase=d.x_5070.iloc[0];ybase=d.y_5070.iloc[0];h=math.sqrt(area*10000)/2
    xmin,ymin,xmax,ymax=county.bounds;entire=[]
    for ix in range(math.floor((xmin-xbase)/250),math.ceil((xmax-xbase)/250)+1):
        for iy in range(math.floor((ymin-ybase)/250),math.ceil((ymax-ybase)/250)+1):
            x=xbase+ix*250;y=ybase+iy*250;g=s.box(x-h,y-h,x+h,y+h)
            if county.covers(g):entire.append((x,y))
    summary['areas'][str(area)]['whole_county_lattice_windows']=len(entire)
    summary['areas'][str(area)]['outside_original_regional_search']=len(entire)-len(d)

layers={
 'water':Index(load(paths(RAW/'loudoun_water_bodies'))),
 'wet':Index(load(paths(RETRY/'nwi')+paths(RAW/'loudoun_wetlands_model'))),
 'building':Index(load(paths(RAW/'loudoun_buildings'))),
 'easement':Index(load(paths(RAW/'loudoun_conservation_easements'))),
 'pad':Index(load(paths(RETRY/'padus'),lambda d:d.GAP_Sts.astype(str).isin(['1','2']))),
 'pavement':Index(load(paths(RAW/'loudoun_road_casings')))
}
roads=layers['pavement'].df;road=Index(roads.loc[roads.RD_TYPE.isin([1,9])])
sample_results=[]
with rasterio.open(OUT/'dem_inputs/slope_percent_epsg5070_10m.tif') as raster:
 for j,(r,g) in enumerate(samples):
    den=g.area;clips={k:l.clip(g) for k,l in layers.items()};prot=s.union_all([clips['easement'],clips['pad']]);obs=s.union_all(list(clips.values()))
    metrics={'water_fraction':clips['water'].area/den,'wetland_fraction':clips['wet'].area/den,'building_fraction':clips['building'].area/den,
             'protected_fraction':prot.area/den,'vector_contiguous_fraction':maxpart(g.difference(obs))/den}
    before=len(errors)
    for k,v in metrics.items():compare(v,r[k],r['window_id']+': '+k)
    check((road.clip(g).area>EPS)==r['road_crossing'],r['window_id']+': classified road')
    # Raster sample uses independent masked rasterio window construction, pixel-center convention.
    xmin,ymin,xmax,ymax=g.bounds;t=raster.transform
    col0=math.ceil((xmin-t.c)/t.a-.5);col1=math.ceil((xmax-t.c)/t.a-.5)
    row0=math.ceil((ymax-t.f)/t.e-.5);row1=math.ceil((ymin-t.f)/t.e-.5)
    a=raster.read(1,window=rasterio.windows.Window(col0,row0,col1-col0,row1-row0),masked=True)
    compare(float(a.mean()),r['mean_slope_percent'],r['window_id']+': slope',1e-4)
    sample_results.append({'window_id':r['window_id'],'area_ha':r['area_ha'],'checks_pass':len(errors)==before,'max_fraction_difference':max(abs(metrics[k]-r[k]) for k in metrics)})
    if j%100==0:print('independent geometry',j,'/',len(samples),'errors',len(errors),flush=True)

comb=pd.read_csv(OUT/'candidate_parcel_combinations.csv',dtype={'pins':str})
links=pd.read_csv(OUT/'window_combination_links.csv')
check(not comb.combination_id.duplicated().any(),'unique combination IDs')
parcel_df=load(paths(REC/'parcel_boundaries_megds_snapshot'));parcel_df['pin']=parcel_df.PA_MCPI.astype(str)
unidentified_union=s.union_all(parcel_df.loc[parcel_df.PA_MCPI.isna()|parcel_df.PA_MCPI.astype(str).str.strip().eq('')].geometry.values)
pin_geoms={p:s.union_all(g.geometry.values) for p,g in parcel_df.groupby('pin')}
gpkg_combo=gp.read_file(OUT/'loudoun_validation.gpkg',layer='candidate_combinations',engine='pyogrio').set_index('record_id')
allgeo=pd.concat([gp.read_file(OUT/'loudoun_validation.gpkg',layer=f'windows_{a}ha',engine='pyogrio') for a in [50,25,10]]).set_index('record_id')
raw_ce=gp.read_file(paths(RAW/'loudoun_conservation_easements')[0],engine='pyogrio').to_crs(5070)
uncertain=[]
for g in raw_ce.loc[~raw_ce.geometry.is_valid].geometry:
    fixed=s.make_valid(g)
    if fixed.area==0 or abs(fixed.area-g.area)>max(1,abs(g.area)*.01):uncertain.append(g.envelope)
for _,r in df.loc[df.regional_retained].iterrows():
    expected=any(g.intersects(allgeo.loc[r.window_id].geometry) for g in uncertain)
    check(expected==r.protected_geometry_uncertain,r.window_id+': unresolved conservation geometry')
unioncache={}
for _,c in comb.iterrows():
    pins=c.pins.split('|');gs=[pin_geoms[p] for p in pins];u=s.union_all(gs);unioncache[c.combination_id]=u
    compare(u.area/10000,c.union_area_ha,c.combination_id+': union area',1e-6)
    check(u.symmetric_difference(gpkg_combo.loc[c.combination_id].geometry).area<.1,c.combination_id+': GPKG union matches original parcels')
    adj={i:set() for i in range(len(gs))}
    for i in range(len(gs)):
        for k in range(i+1,len(gs)):
            if gs[i].boundary.intersection(gs[k].boundary).length>=1:adj[i].add(k);adj[k].add(i)
    seen={0};queue=[0]
    while queue:
        for k in adj[queue.pop()]-seen:seen.add(k);queue.append(k)
    check(len(seen)==len(gs),c.combination_id+': independently connected PIN graph')
    for _,link in links.loc[(links.combination_id==c.combination_id)&links.combination_status.eq('candidate')].iterrows():
        gap=allgeo.loc[link.window_id].geometry.difference(u).area
        check(gap<=1+.01,link.window_id+': complete parcel coverage')
        compare(gap,link.coverage_gap_m2,link.window_id+': coverage gap',.01)

# Attribute joins are independently checked for every reported window--PIN pair.
parcel_rows=pd.read_csv(OUT/'parcel_results.csv',dtype={'pin':str},keep_default_na=False)
owners=collections.defaultdict(set)
for p in paths(RAW/'stacked_parcels_owner'):
    for f in json.loads(p.read_text())['features']:
        a={k.split('.')[-1]:v for k,v in f['properties'].items()}
        if a.get('PA_MCPI') and a.get('OWNER'):owners[str(a['PA_MCPI'])].add(str(a['OWNER']))
for _,r in parcel_rows.iterrows():
    check(r.owner_records=='|'.join(sorted(owners.get(r.pin,set()))),r.window_id+': owner record join '+r.pin)
    compare(pin_geoms[r.pin].area/10000,r.parcel_area_ha,r.window_id+': full parcel area '+r.pin,1e-6)
    compare(pin_geoms[r.pin].intersection(allgeo.loc[r.window_id].geometry).area/10000,r.footprint_intersection_ha,r.window_id+': parcel intersection '+r.pin,1e-6)

utilities={k:load(paths(RAW/d)) for k,d in [('power','loudoun_major_power_lines'),('substation','existing_substations'),('reclaimed_pipe','reclaimed_water_pipe_line')]}
deq=load(paths(RAW/'virginia_deq_power_transmission_lines'))
def check_deq(g,r,key):
    distances=deq.geometry.distance(g);minimum=distances.min()
    compare(minimum,r['distance_deq_power_m'],key+': independent DEQ nearest line',.05)
    nearest=deq.loc[(distances-minimum).abs().le(.0001)]
    check(str(r['nearest_deq_power_owner_record']) in set(nearest.OWNER.fillna('not_recorded').astype(str)),key+': nearest DEQ owner record, ties allowed')
zones={k:Index(load(paths(RAW/d), (lambda df:df.ServiceType.isin(['W','Both'])) if k=='service' else None)) for k,d in [('service','water_service_areas'),('pressure','water_pressure_zones'),('reclaimed_service','reclaimed_service_area'),('sewershed','sewersheds')]}
zones['water_service']=zones['service']
zones['sewer_service']=Index(load(paths(RAW/'water_service_areas'),lambda d:d.ServiceType.isin(['WW','Both'])))
zones['central_water_service']=Index(load(paths(RAW/'water_service_areas'),lambda d:d.ServiceType.isin(['W','Both'])&d.CommunitySystem.eq(0)))
for _,r in df.loc[df.screen_status.eq('spatial_pass')].iterrows():
    g=allgeo.loc[r.window_id].geometry
    unidentified_area=unidentified_union.intersection(g).area
    compare(unidentified_area,r['unidentified_parcel_intersection_m2'],r.window_id+': unidentified parcel area',.01)
    if r.candidate_combination_count>0:check(unidentified_area<=1,r.window_id+': candidate does not depend on unidentified parcels')
    check_deq(g,r,r.window_id)
    for k,udf in utilities.items():compare(float(s.distance(udf.geometry.values,g).min()),r['distance_'+k+'_m'],r.window_id+': distance '+k,.05)
    for k,idx in zones.items():compare(idx.clip(g).area/g.area,r[k+'_fraction'],r.window_id+': '+k)
    for status in ['Built','Approved']:
        u=utilities['power'].loc[utilities['power'].MA_STATUS.eq(status)]
        compare(float(s.distance(u.geometry.values,g).min()),r['distance_power_'+status.lower()+'_m'],r.window_id+': '+status+' power distance',.05)
for _,c in comb.iterrows():
    g=unioncache[c.combination_id]
    check_deq(g,c,c.combination_id)
    for k,udf in utilities.items():compare(float(s.distance(udf.geometry.values,g).min()),c['distance_'+k+'_m'],c.combination_id+': distance '+k,.05)
    for status in ['Built','Approved']:
        u=utilities['power'].loc[utilities['power'].MA_STATUS.eq(status)]
        compare(float(s.distance(u.geometry.values,g).min()),c['distance_power_'+status.lower()+'_m'],c.combination_id+': '+status+' power distance',.05)
    compare(zones['service'].clip(g).area/g.area,c['service_fraction'],c.combination_id+': water coverage')

with rasterio.open(OUT/'dem_inputs/slope_percent_epsg5070_10m.tif') as raster:
    from rasterio.features import geometry_mask
    inside=geometry_mask([county.buffer(100)],out_shape=raster.shape,transform=raster.transform,invert=True,all_touched=True)
    check(not np.ma.getmaskarray(raster.read(1,masked=True))[inside].any(),'independent full county plus 100m slope coverage')
for p,h in json.loads((OUT/'dem_inputs/dem_audit.json').read_text())['source_sha256'].items():check(sha(p)==h,'DEM raw hash unchanged '+p)

front=pd.read_csv(OUT/'pareto_priorities.csv',float_precision='round_trip')
scenario_rules=json.loads((OUT/'utility_scenarios.json').read_text())
scenario_rows=pd.read_csv(OUT/'utility_scenario_candidates.csv')
scenario_counts=pd.read_csv(OUT/'utility_scenario_counts.csv')
for name,cols in scenario_rules['scenarios'].items():
    for area in [50,25,10]:
        expected=df.loc[df.area_ha.eq(area)&df.candidate_combination_count.fillna(0).gt(0)]
        for col in cols:expected=expected.loc[expected[col].ge(scenario_rules['full_footprint_coverage_fraction_min'])]
        found=scenario_rows.loc[scenario_rows.scenario.eq(name)&scenario_rows.area_ha.eq(area)]
        check(set(expected.window_id)==set(found.window_id),f'{name}/{area}: independently checked conditional water-service screening')
        cnt=scenario_counts.loc[scenario_counts.scenario.eq(name)&scenario_counts.area_ha.eq(area)].iloc[0]
        check(cnt.candidate_windows==len(expected),f'{name}/{area}: utility scenario window count')
        ids=links.loc[links.window_id.isin(expected.window_id)&links.combination_status.eq('candidate'),'combination_id']
        check(cnt.unique_combinations==ids.nunique(),f'{name}/{area}: utility scenario combination count')
for area in [50,25,10]:
    pop=df.loc[df.area_ha.eq(area)&df.get('candidate_combination_count',pd.Series(0,index=df.index)).fillna(0).gt(0)]
    check(np.isfinite(pop[['db_degree_hours_30','wb_degree_hours_21','bws_score','bwd_score','drr_score','land_conversion_fraction']].to_numpy()).all(),f'{area}: all Pareto objectives finite')
    for heat in ['db_degree_hours_30','wb_degree_hours_21']:
        for water in ['bws_score','bwd_score','drr_score']:
            expected=[]
            for _,r in pop.iterrows():
                # DataFrame dominance expression, no shared sorting or production function.
                le=pop[heat].le(r[heat])&pop[water].le(r[water])&pop.land_conversion_fraction.le(r.land_conversion_fraction)
                lt=pop[heat].lt(r[heat])|pop[water].lt(r[water])|pop.land_conversion_fraction.lt(r.land_conversion_fraction)
                if not (le&lt).any():expected.append(r.window_id)
            found=front.loc[front.area_ha.eq(area)&front.heat_metric.eq(heat)&front.water_metric.eq(water),'window_id']
            check(set(expected)==set(found),f'{area} {heat} {water}: independently recomputed entire Pareto set')
for p,h in json.loads((OUT/'source_hashes.json').read_text()).items():check(sha(p)==h,'source hash unchanged '+p)
for p,h in json.loads((OUT/'utility_supplement_source_hashes.json').read_text()).items():check(sha(p)==h,'utility supplement hash unchanged '+p)
for r in json.loads((OUT/'regional_input_manifest.json').read_text()):check(sha(r['path'])==r['sha256'],'regional source unchanged '+r['path'])
pd.DataFrame(sample_results).to_csv(OUT/'independent_geometry_checks.csv',index=False)
(OUT/'scope_audit.json').write_text(json.dumps(summary['areas'],indent=2)+'\n')
report={'status':'PASS' if not errors else 'FAIL','implementation':'Shapely 2 / PROJ / rasterio independent of QGIS production implementation; GEOS kernel is shared',
        'checks':len(tests),'errors':errors,'geometry_samples':len(samples),'all_candidate_geometry_checked':True,'all_combinations_checked':True,
        'all_pareto_sets_checked':True,'elapsed_s':time.time()-START,'scope':summary['areas']}
(OUT/'independent_verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(report,ensure_ascii=False,indent=2))
if errors:raise SystemExit(1)
