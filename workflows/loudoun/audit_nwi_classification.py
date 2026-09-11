"""Read-only sensitivity of county aquatic gate. Baseline obstacles unchanged.
Alternative assigns pond/lake/riverine to water and retains emergent/forested/Other
plus county model as wetland; all features remain continuity obstacles.
"""
from pathlib import Path
import os
import hashlib,pickle,json,time
import numpy as np,pandas as pd,shapely as s
BASE=Path(os.environ['LOUDOUN_DATA_ROOT'])
ROOT=Path(__file__).resolve().parent
V=BASE/'qgis_validation_v5';RAW=BASE/'acquisition_20260909/raw';RETRY=BASE/'acquisition_20260909_retry/raw'
def paths(p): return sorted(p.glob('page_*.geojson')) or [p/'data.geojson']
def load(p):
 c=V/'projected_cache'/(hashlib.sha256(str(p).encode()).hexdigest()[:24]+'.pickle')
 d=pickle.load(c.open('rb'));assert hashlib.sha256(p.read_bytes()).hexdigest()==d['sha256']
 return [(s.from_wkb(w),a) for w,a in d['features']]
def val(a,k):return next((v for n,v in a.items() if n.split('.')[-1].lower()==k.lower()),None)
class Layer:
 def __init__(self,gs):self.gs=np.array(gs,dtype=object);self.idx=s.STRtree(self.gs)
 def clip(self,g):
  ids=self.idx.query(g,predicate='intersects');return s.union_all(s.intersection(self.gs[ids],g))
nwi=[x for p in paths(RETRY/'nwi') for x in load(p)]
model=[g for p in paths(RAW/'loudoun_wetlands_model') for g,a in load(p)]
water=[g for p in paths(RAW/'loudoun_water_bodies') for g,a in load(p)]
aquatic={'Freshwater Pond','Lake','Riverine'}
wet=[g for g,a in nwi if val(a,'WETLAND_TYPE') not in aquatic]+model
other=[g for g,a in nwi if val(a,'WETLAND_TYPE') in aquatic]
ls={'baseline':Layer([g for g,a in nwi]+model),'classified_wet':Layer(wet),'classified_water':Layer(water+other)}
rows=[];start=time.time()
for area in [10,25,50]:
 df=pd.read_csv(V/f'window_results_{area}ha.csv',low_memory=False);df=df[df.regional_retained]
 for i,r in enumerate(df.itertuples()):
  h=(area*10000)**.5/2;g=s.box(r.x_5070-h,r.y_5070-h,r.x_5070+h,r.y_5070+h)
  vals={k:l.clip(g).area/g.area for k,l in ls.items()}
  assert abs(vals['baseline']-r.wetland_fraction)<1e-7,(r.window_id,vals['baseline'],r.wetland_fraction)
  reasons=set(str(r.county_failure_reasons).split(';'))-{'nan','water','wetland',''}
  altpass=not reasons and vals['classified_water']<=.05 and vals['classified_wet']<=.05
  rows.append({'window_id':r.window_id,'area_ha':area,'baseline_pass':r.screen_status=='spatial_pass','classified_pass':altpass,'baseline_aquatic_fraction':vals['baseline'],'classified_wetland_fraction':vals['classified_wet'],'classified_water_fraction':vals['classified_water'],'baseline_water_fraction':r.water_fraction})
  if i%2000==0:print(area,i,round(time.time()-start,1),flush=True)
 df2=pd.DataFrame(rows);df2.to_csv(ROOT/'nwi_classification_window_audit.csv',index=False)
df=pd.DataFrame(rows);out=[]
for a,g in df.groupby('area_ha'):
 out.append({'area_ha':int(a),'evaluated':len(g),'baseline_count':int(g.baseline_pass.sum()),'classified_count':int(g.classified_pass.sum()),'gained':int((g.classified_pass&~g.baseline_pass).sum()),'lost':int((~g.classified_pass&g.baseline_pass).sum())})
(ROOT/'nwi_classification_summary.json').write_text(json.dumps({'baseline_reproduction':'PASS all regional-retained wet fractions within 1e-7','classification':{'water':sorted(aquatic),'wetland':'remaining NWI categories plus county wetland model'},'continuity':'unchanged: union of all obstacle geometries identical under this reassignment','scope':'county environmental stage before parcel and S1 gates; baseline frozen','areas':out,'elapsed_seconds':time.time()-start},indent=2))
print(out,flush=True)
