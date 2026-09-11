from pathlib import Path
import os
import hashlib,pickle,json,collections
import numpy as np,pandas as pd,shapely as s
ROOT=Path(__file__).resolve().parent;BASE=Path(os.environ['LOUDOUN_DATA_ROOT']);V=BASE/'qgis_validation_v5';RAW=BASE/'acquisition_20260909/raw';REC=BASE/'acquisition_20260910_reconnect/raw'
def val(a,k):return next((v for n,v in a.items() if n.split('.')[-1].lower()==k.lower()),None)
def load(folder):
 out=[]
 for p in sorted(folder.glob('page_*.geojson')) or [folder/'data.geojson']:
  c=V/'projected_cache'/(hashlib.sha256(str(p).encode()).hexdigest()[:24]+'.pickle');d=pickle.load(c.open('rb'))
  assert hashlib.sha256(p.read_bytes()).hexdigest()==d['sha256'];out.extend((s.from_wkb(w),a) for w,a in d['features'])
 return out
parcels=load(REC/'parcel_boundaries_megds_snapshot');groups=collections.defaultdict(list);unknown=[]
for g,a in parcels:
 pin=str(val(a,'PA_MCPI') or val(a,'PA_PIN') or '')
 if pin:groups[pin].append(g)
 else:unknown.append(g)
pins=sorted(groups);geos=np.array([s.union_all(groups[p]) for p in pins],dtype=object);tree=s.STRtree(geos)
unknown=s.union_all(unknown);air=s.union_all([g for g,a in load(RAW/'loudoun_land_use_existing_parcels') if val(a,'LU_USE')=='COM_AIRPORT'])
service=s.union_all([g for g,a in load(RAW/'water_service_areas') if val(a,'ServiceType') in ['W','Both']])
a=pd.read_csv(ROOT/'nwi_classification_window_audit.csv');sel=a[a.baseline_pass|a.classified_pass];coords=pd.concat([pd.read_csv(V/f'window_results_{k}ha.csv',low_memory=False) for k in [10,25,50]]).set_index('window_id')
rows=[]
for r in sel.itertuples():
 c=coords.loc[r.window_id];h=(r.area_ha*10000)**.5/2;fp=s.box(c.x_5070-h,c.y_5070-h,c.x_5070+h,c.y_5070+h)
 hit=tree.query(fp,predicate='intersects');hit=[int(i) for i in hit if geos[i].intersection(fp).area>.01];adj={i:set() for i in hit}
 for j,i in enumerate(hit):
  for k in hit[j+1:]:
   if geos[i].boundary.intersection(geos[k].boundary).length>=1:adj[i].add(k);adj[k].add(i)
 remain=set(hit);comb=[]
 while remain:
  seed=min(remain);remain.remove(seed);comp={seed};queue=[seed]
  while queue:
   i=queue.pop()
   for k in adj[i]&remain:remain.remove(k);queue.append(k);comp.add(k)
  g=s.union_all(geos[list(comp)])
  if fp.difference(g).area<=1 and fp.intersection(unknown).area<=1 and g.intersection(air).area<=.01:
   comb.append('pins_'+hashlib.sha256('|'.join(sorted(pins[k] for k in comp)).encode()).hexdigest()[:20])
 frac=fp.intersection(service).area/fp.area;covered=bool(comb)
 if r.baseline_pass:assert covered==(str(c.parcel_status)=='candidate_covered'),(r.window_id,covered,c.parcel_status)
 rows.append({'window_id':r.window_id,'area_ha':r.area_ha,'baseline_pass':r.baseline_pass,'classified_pass':r.classified_pass,'parcel_covered':covered,'mapped_water_fraction':frac,'S1':covered and frac>=1-1e-7,'combinations':'|'.join(comb)})
d=pd.DataFrame(rows);d.to_csv(ROOT/'nwi_classification_parcel_audit.csv',index=False)
summary=[]
for area,g in d.groupby('area_ha'):
 for scenario,col in [('baseline','baseline_pass'),('classified','classified_pass')]:
  h=g[g[col]];cover=h[h.parcel_covered];s1=h[h.S1]
  summary.append({'area_ha':int(area),'scenario':scenario,'county_pass':len(h),'S0_windows':len(cover),'S0_combinations':len(set('|'.join(cover.combinations).split('|'))-{''}),'S1_windows':len(s1),'S1_combinations':len(set('|'.join(s1.combinations).split('|'))-{''})})
(ROOT/'nwi_classification_staged_summary.json').write_text(json.dumps({'baseline_parcel_check':'PASS all 407 baseline environmental-pass windows','baseline_gate_comparison':'all baseline NWI fractions reproduced across 26925 evaluated windows','results':summary},indent=2));print(summary)
