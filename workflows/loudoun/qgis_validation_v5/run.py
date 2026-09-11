"""QGIS deterministic region-to-parcel application; source snapshots read-only."""
from pathlib import Path
import csv, json, math, hashlib, time, collections, os, pickle
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from qgis.core import (QgsApplication,QgsVectorLayer,QgsGeometry,QgsFeature,QgsSpatialIndex,
    QgsCoordinateReferenceSystem,QgsCoordinateTransform,QgsProject,QgsPointXY,QgsRectangle,
    QgsVectorFileWriter,QgsField,QgsWkbTypes)
from qgis.PyQt.QtCore import QVariant
from osgeo import gdal
import numpy as np

ROOT=Path(__file__).resolve().parent; OUT=ROOT; BASE=ROOT.parent
RAW=BASE/'acquisition_20260909/raw'; RETRY=BASE/'acquisition_20260909_retry/raw'
RECONNECT=BASE/'acquisition_20260910_reconnect/raw'
RULE=json.loads((ROOT/'rules.json').read_text()); EPS=RULE['intersection_tolerance_m2']
if os.environ.get('WINDOW_AREA'):
    RULE['areas_ha']=[int(os.environ['WINDOW_AREA'])]
    OUT=ROOT/'area_shards'/os.environ['WINDOW_AREA'];OUT.mkdir(parents=True,exist_ok=True)
APP=QgsApplication([],False); APP.initQgis(); CRS=QgsCoordinateReferenceSystem('EPSG:5070')
START=time.time(); SOURCE_HASH={}; REPAIR=[]; LAYER_STATS=[]

def log(event,**kw):
    r={'elapsed_s':round(time.time()-START,1),'event':event,**kw}
    print(json.dumps(r,ensure_ascii=False),flush=True)
    with (OUT/'run_log.jsonl').open('a') as f: f.write(json.dumps(r,ensure_ascii=False)+'\n')
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()
def paths(d):
    pp=sorted(d.glob('page_*.geojson'))
    return pp or ([d/'data.geojson'] if (d/'data.geojson').exists() else [])
def attrs(f):
    return {x.name(): (None if f[x.name()] is None or str(f[x.name()])=='NULL' else f[x.name()]) for x in f.fields()}
def val(a,k):
    return next((v for n,v in a.items() if n.split('.')[-1].lower()==k.lower()),None)
def uni(gs):
    gs=[g for g in gs if g is not None and not g.isEmpty()]
    if not gs:return QgsGeometry.fromWkt('POLYGON EMPTY')
    u=QgsGeometry.unaryUnion(gs)
    if u.isNull() or u.lastError():raise RuntimeError('union failed '+u.lastError())
    return u
def inter(a,b):
    g=a.intersection(b)
    if g.lastError():raise RuntimeError('intersection failed '+g.lastError())
    return g
def polymax(g):
    if g.isEmpty():return 0.0
    if g.isMultipart():return max([polymax(x) for x in g.asGeometryCollection()] or [0.0])
    return g.area() if g.type()==2 else 0.0

class Layer:
    def __init__(self,name,files,predicate=None):
        if not files:raise RuntimeError('missing '+name)
        log('layer_start',layer=name,files=len(files))
        self.name=name;self.g={};self.a={};self.idx=QgsSpatialIndex()
        self.uncertain=[]
        stats={'layer':name,'read':0,'included':0,'null':0,'repaired':0,'failed':0,'filtered':0}
        for p in files:
            SOURCE_HASH[str(p)]=sha(p)
            cache=ROOT/'projected_cache'/(hashlib.sha256(str(p).encode()).hexdigest()[:24]+'.pickle')
            if cache.exists():
                SOURCE_HASH[str(cache)]=sha(cache)
                with cache.open('rb') as f:prepared=pickle.load(f)
                assert prepared['sha256']==SOURCE_HASH[str(p)],'source/cache hash mismatch'
                for rec in prepared['repairs']:
                    REPAIR.append({'layer':name,**{k:v for k,v in rec.items() if k!='repair_engine'}});stats['repaired']+=1
                for rec in prepared['uncertain']:
                    g=QgsGeometry();g.fromWkb(rec['envelope_wkb']);self.uncertain.append(g)
                for wkb,a in prepared['features']:
                    stats['read']+=1
                    if predicate and not predicate(a):stats['filtered']+=1;continue
                    g=QgsGeometry();g.fromWkb(wkb)
                    if g.isNull() or g.isEmpty():raise RuntimeError('invalid prepared geometry '+name)
                    i=len(self.g)+1;self.g[i]=g;self.a[i]=a;nf=QgsFeature(i);nf.setGeometry(g);self.idx.addFeature(nf)
                continue
            l=QgsVectorLayer(str(p),name,'ogr')
            if not l.isValid() or not l.crs().isValid():raise RuntimeError('invalid layer '+str(p))
            tr=QgsCoordinateTransform(l.crs(),CRS,QgsProject.instance())
            for f in l.getFeatures():
                stats['read']+=1;a=attrs(f)
                if predicate and not predicate(a):stats['filtered']+=1;continue
                g=QgsGeometry(f.geometry())
                if g.isNull() or g.isEmpty():
                    stats['null']+=1
                    raise RuntimeError('core input null geometry '+name+' '+str(f.id()))
                g.transform(tr)
                if not g.isGeosValid():
                    before=g.area();g=g.makeValid()
                    if g.isNull() or g.isEmpty() or not g.isGeosValid():raise RuntimeError('repair failed '+name)
                    stats['repaired']+=1
                    REPAIR.append({'layer':name,'file':str(p),'source_id':val(a,'OBJECTID') or f.id(),'before_area_m2':before,'after_area_m2':g.area(),'delta_m2':g.area()-before,'valid_after':True})
                i=len(self.g)+1;self.g[i]=g;self.a[i]=a
                nf=QgsFeature(i);nf.setGeometry(g);self.idx.addFeature(nf)
        stats['included']=len(self.g);LAYER_STATS.append(stats);log('layer_ready',**stats)
    def hits(self,g):
        return [i for i in self.idx.intersects(g.boundingBox()) if self.g[i].intersects(g)]
    def clip(self,g):return uni([inter(self.g[i],g) for i in self.hits(g)])
    def nearest(self,g):
        # All features: bbox/centroid nearest-neighbor shortcuts are not exact for polygons.
        return min((g.distance(x) for x in self.g.values()),default=None)
    def labels(self,g,key):
        return sorted({str(val(self.a[i],key)) for i in self.hits(g) if val(self.a[i],key) is not None and inter(self.g[i],g).area()>EPS})

def writecsv(name,rows,fields=None):
    keys=fields or list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def writegeo(name,records):
    l=QgsVectorLayer('MultiPolygon?crs=EPSG:5070',name,'memory')
    l.dataProvider().addAttributes([QgsField('record_id',QVariant.String),QgsField('status',QVariant.String),QgsField('area_ha',QVariant.Double)])
    l.updateFields()
    for g,ident,status,area in records:
        g=QgsGeometry(g);g.convertToMultiType();f=QgsFeature(l.fields());f.setGeometry(g);f.setAttributes([ident,status,area]);l.dataProvider().addFeatures([f])
    dest=OUT/'loudoun_validation.gpkg';opt=QgsVectorFileWriter.SaveVectorOptions();opt.driverName='GPKG';opt.layerName=name
    opt.actionOnExistingFile=QgsVectorFileWriter.CreateOrOverwriteLayer if dest.exists() else QgsVectorFileWriter.CreateOrOverwriteFile
    ret=QgsVectorFileWriter.writeAsVectorFormatV3(l,str(dest),QgsProject.instance().transformContext(),opt)
    if ret[0]!=QgsVectorFileWriter.NoError:raise RuntimeError(str(ret))

def number(r,k):
    try:return float(r[k])
    except (ValueError,TypeError,KeyError):return float('nan')
def boolean(r,k):return str(r.get(k,'')).lower()=='true'
def regional_gate(r):
    fail=[]
    for k,t in [('water_fraction',.05),('wetland_fraction',.05),('mean_slope_percent',10),('dense_developed_fraction',.1)]:
        v=number(r,k)
        if not math.isfinite(v) or v>t:fail.append(k)
    b=number(r,'building_area_ha_exact')/number(r,'area_ha')
    if not math.isfinite(b) or b>.02:fail.append('building')
    for k in ['protected_overlap','major_road_crossing']:
        if boolean(r,k):fail.append(k)
    c=number(r,'newbuild_max_contiguous_20m_ha')/number(r,'area_ha')
    if not math.isfinite(c) or c<.8:fail.append('continuity')
    return fail

def slope_mean(g,ds):
    gt=ds.GetGeoTransform();e=g.boundingBox();band=ds.GetRasterBand(1)
    x0=max(0,int(math.ceil((e.xMinimum()-gt[0])/gt[1]-.5)));x1=min(ds.RasterXSize,int(math.ceil((e.xMaximum()-gt[0])/gt[1]-.5)))
    y0=max(0,int(math.ceil((e.yMaximum()-gt[3])/gt[5]-.5)));y1=min(ds.RasterYSize,int(math.ceil((e.yMinimum()-gt[3])/gt[5]-.5)))
    a=band.ReadAsArray(x0,y0,x1-x0,y1-y0);nd=band.GetNoDataValue();mask=np.isfinite(a)&(a!=nd)
    coverage=float(mask.mean())
    return (float(a[mask].mean()) if mask.any() else None),coverage
def square(x,y,area):
    h=math.sqrt(area*10000)/2
    return QgsGeometry.fromRect(QgsRectangle(x-h,y-h,x+h,y+h))
def nondominated(rows,cols):
    # Independent finite-set vector comparisons, all ties preserved.
    a=np.array([[r[c] for c in cols] for r in rows],dtype=float)
    return [i for i,x in enumerate(a) if np.isfinite(x).all() and not np.any(np.all(a<=x,axis=1)&np.any(a<x,axis=1))]

def main():
    if (OUT/'summary.json').exists():raise RuntimeError('completed output frozen; use a new directory')
    log('run_start',pid=os.getpid(),dem='full_county_n39_n40',rules_sha256=sha(ROOT/'rules.json'),areas=RULE['areas_ha'],resume=os.environ.get('WINDOWS_READY'))
    county=Layer('county',paths(RAW/'loudoun_county_boundary'));cg=uni(list(county.g.values()))
    buildings=Layer('buildings',paths(RAW/'loudoun_buildings'))
    roads=Layer('pavement',paths(RAW/'loudoun_road_casings'))
    road_ids={i for i,a in roads.a.items() if val(a,'RD_TYPE') in [1,9]}
    water=Layer('water',paths(RAW/'loudoun_water_bodies'))
    wet=Layer('wetlands',paths(RETRY/'nwi')+paths(RAW/'loudoun_wetlands_model'))
    easement=Layer('conservation_easements',paths(RAW/'loudoun_conservation_easements'))
    pad=Layer('padus_gap12',paths(RETRY/'padus'),lambda a:str(val(a,'GAP_Sts')) in ['1','2'])
    ds_path=ROOT/'dem_inputs/slope_percent_epsg5070_10m.tif'
    SOURCE_HASH[str(ds_path)]=sha(ds_path);ds=gdal.Open(str(ds_path))
    if not ds:raise RuntimeError('missing slope')
    allrows=[];geoms={};passes=[];summary={}
    for area in RULE['areas_ha']:
        inpath=ROOT/f'regional_{area}ha.csv';SOURCE_HASH[str(inpath)]=sha(inpath)
        rows=[];counts=collections.Counter()
        if os.environ.get('WINDOWS_READY')=='1':
            with (OUT/f'window_results_{area}ha.csv').open(encoding='utf-8-sig') as f:
                for rawrow in csv.DictReader(f):
                    r={}
                    for k,v in rawrow.items():
                        if v=='':r[k]=None if k not in ['regional_failure_reasons','county_failure_reasons'] else ''
                        elif v in ['True','False']:r[k]=v=='True'
                        else:
                            try:r[k]=float(v)
                            except ValueError:r[k]=v
                    r['area_ha']=int(r['area_ha']);rows.append(r);geoms[r['window_id']]=square(r['x_5070'],r['y_5070'],area)
                    counts['county_windows']+=1
                    if r['regional_retained']:counts['regional_retained']+=1
                    if r['screen_status']=='spatial_pass':passes.append(r);counts['spatial_pass']+=1
                    elif r['screen_status']=='county_fail':counts['county_fail']+=1
            allrows.extend(rows);summary[str(area)]=dict(counts)
            writegeo(f'windows_{area}ha',[(geoms[r['window_id']],r['window_id'],r['screen_status'],area) for r in rows])
            log('area_screen_resumed',area=area,**counts)
            continue
        with inpath.open() as f: incoming=list(csv.DictReader(f))
        for r in incoming:
            x=number(r,'x_5070');y=number(r,'y_5070');fp=square(x,y,area)
            if not cg.boundingBox().contains(fp.boundingBox()) or not cg.contains(fp):continue
            wid=r['window_id'];geoms[wid]=fp;rf=regional_gate(r);counts['county_windows']+=1
            row={'window_id':wid,'area_ha':area,'x_5070':x,'y_5070':y,'regional_retained':not rf,'regional_failure_reasons':';'.join(rf),
                 'dense_developed_fraction':number(r,'dense_developed_fraction'),'land_conversion_fraction':number(r,'land_conversion_fraction'),
                 'regional_contiguous_fraction':number(r,'newbuild_max_contiguous_20m_ha')/area,
                 'db_degree_hours_30':number(r,'db_degree_hours_30'),'wb_degree_hours_21':number(r,'wb_degree_hours_21'),
                 'bws_score':number(r,'bws_score'),'bwd_score':number(r,'bwd_score'),'drr_score':number(r,'drr_score'),
                 'capacity_status':'unknown_request_required','control_status':'unknown_request_required',
                 'screen_status':'regional_fail','county_failure_reasons':'','county_metrics_status':'not_evaluated_regional_fail',
                 'water_fraction':None,'wetland_fraction':None,'building_fraction':None,'protected_fraction':None,
                'road_crossing':None,'mean_slope_percent':None,'slope_valid_fraction':None,'vector_contiguous_fraction':None,'protected_geometry_uncertain':None}
            if not rf:
                counts['regional_retained']+=1;den=fp.area()
                wu=water.clip(fp);we=wet.clip(fp);bu=buildings.clip(fp);eu=easement.clip(fp);pu=pad.clip(fp)
                pr=uni([eu,pu]);pa=roads.clip(fp)
                road_cross=any(inter(roads.g[i],fp).area()>EPS for i in roads.hits(fp) if i in road_ids)
                sl,sc=slope_mean(fp,ds)
                obs=uni([wu,we,bu,pr,pa]);avail=fp.difference(obs) if not obs.isEmpty() else fp
                if avail.lastError():raise RuntimeError(avail.lastError())
                cont=polymax(avail)/den
                uncertain=any(fp.intersects(g) for g in easement.uncertain)
                row.update(water_fraction=wu.area()/den,wetland_fraction=we.area()/den,building_fraction=bu.area()/den,
                           protected_fraction=pr.area()/den,road_crossing=road_cross,mean_slope_percent=sl,slope_valid_fraction=sc,vector_contiguous_fraction=cont,
                           county_metrics_status='exact_qgis_union',protected_geometry_uncertain=uncertain)
                cf=[]
                for name,t in [('water',.05),('wetland',.05),('building',.02)]:
                    if row[name+'_fraction']>t:cf.append(name)
                if pr.area()>EPS:cf.append('protected')
                if uncertain:cf.append('protected_geometry_uncertain')
                if road_cross:cf.append('classified_road')
                if sl is None or sc<1:cf.append('slope_missing')
                elif sl>10:cf.append('slope')
                if cont<.8:cf.append('continuity')
                row['county_failure_reasons']=';'.join(cf);row['screen_status']='county_fail' if cf else 'spatial_pass'
                if not cf:passes.append(row);counts['spatial_pass']+=1
                else:counts['county_fail']+=1
            rows.append(row)
            if counts['county_windows']%2000==0:log('windows',area=area,**counts)
        allrows.extend(rows);summary[str(area)]=dict(counts)
        writecsv(f'window_results_{area}ha.csv',rows);writegeo(f'windows_{area}ha',[(geoms[r['window_id']],r['window_id'],r['screen_status'],area) for r in rows])
        log('area_screen_done',area=area,**counts)
    if os.environ.get('WINDOW_ONLY')=='1':
        (OUT/'window_checkpoint.json').write_text(json.dumps({'areas':summary,'source_hashes':SOURCE_HASH,'layer_stats':LAYER_STATS,'repairs':REPAIR},indent=2))
        log('window_shard_complete');os._exit(0)
    log('parcel_stage_start',spatial_passes=len(passes))
    parcels=Layer('parcels',paths(RECONNECT/'parcel_boundaries_megds_snapshot'))
    landuse=Layer('landuse',paths(RAW/'loudoun_land_use_existing_parcels'))
    zoning=Layer('zoning',paths(RAW/'loudoun_zoning'))
    power=Layer('county_power',paths(RAW/'loudoun_major_power_lines'))
    subst=Layer('substation_proxy',paths(RAW/'existing_substations'))
    pipe=Layer('reclaimed_pipe',paths(RAW/'reclaimed_water_pipe_line'))
    service=Layer('service',paths(RAW/'water_service_areas'))
    pressure=Layer('pressure',paths(RAW/'water_pressure_zones'))
    reclaimed=Layer('reclaimed_service',paths(RAW/'reclaimed_service_area'))
    sewer=Layer('sewersheds',paths(RAW/'sewersheds'))
    # Supplemental overlays are contextual flags, not invented legal exclusions.
    rscr=Layer('rscr_min_width',paths(RETRY/'rscr_min_width'))
    owners=collections.defaultdict(set)
    for p in paths(RAW/'stacked_parcels_owner'):
        SOURCE_HASH[str(p)]=sha(p)
        for f in json.loads(p.read_text())['features']:
            a=f['properties'];pin=str(val(a,'PA_MCPI') or '');owner=val(a,'OWNER')
            if pin and owner not in [None,'','NULL']:owners[pin].add(str(owner))
    pin_geoms=collections.defaultdict(list);unidentified=[]
    for i,a in parcels.a.items():
        pin=str(val(a,'PA_MCPI') or val(a,'PA_PIN') or '')
        if not pin:
            unidentified.append(i);continue
        pin_geoms[pin].append(parcels.g[i])
    (OUT/'unidentified_parcel_features.json').write_text(json.dumps([{'source_objectid':val(parcels.a[i],'OBJECTID'),'source_type':val(parcels.a[i],'PA_TYPE'),'area_m2':parcels.g[i].area(),'status':'No PIN; not assigned an invented parcel identifier'} for i in unidentified],indent=2))
    grouped={pin:uni(gs) for pin,gs in pin_geoms.items()}
    parcelrows=[];combos={};links=[];combog={};windowparcel=[]
    for j,r in enumerate(passes):
        wid=r['window_id'];fp=geoms[wid];den=fp.area()
        hitpins=sorted({str(val(parcels.a[i],'PA_MCPI') or val(parcels.a[i],'PA_PIN')) for i in parcels.hits(fp) if i not in unidentified and inter(parcels.g[i],fp).area()>EPS})
        unidentified_area=uni([inter(parcels.g[i],fp) for i in unidentified if parcels.g[i].intersects(fp)]).area()
        r['unidentified_parcel_intersection_m2']=unidentified_area
        hitunion=uni([grouped[p] for p in hitpins]);cover=inter(hitunion,fp).area()/den
        adj={p:set() for p in hitpins}
        for i,p in enumerate(hitpins):
            for q in hitpins[i+1:]:
                if not grouped[p].boundingBox().intersects(grouped[q].boundingBox()):continue
                # QGIS boundary via engine-independent WKT in verifier; QGIS uses polygonToLine equivalent rings.
                bp=QgsGeometry(grouped[p].constGet().boundary());bq=QgsGeometry(grouped[q].constGet().boundary())
                shared=inter(bp,bq).length()
                if shared>=RULE['parcel_adjacency_shared_boundary_m']:adj[p].add(q);adj[q].add(p)
        remaining=set(hitpins);components=[]
        while remaining:
            seed=min(remaining);remaining.remove(seed);comp={seed};stack=[seed]
            while stack:
                p=stack.pop()
                for q in sorted(adj[p]&remaining):remaining.remove(q);comp.add(q);stack.append(q)
            components.append(sorted(comp))
        r['parcel_union_coverage_fraction']=cover
        for label,l in [('power',power),('substation',subst),('reclaimed_pipe',pipe)]:r['distance_'+label+'_m']=l.nearest(fp)
        for label,l in [('service',service),('pressure',pressure),('reclaimed_service',reclaimed),('sewershed',sewer)]:r[label+'_fraction']=l.clip(fp).area()/den
        r['rscr_min_width_fraction']=rscr.clip(fp).area()/den
        r['network_distance_m']=None;r['zoning_permission_status']='not_determined'
        for p in hitpins:
            g=grouped[p];parcelrows.append({'window_id':wid,'area_ha':r['area_ha'],'pin':p,'parcel_area_ha':g.area()/10000,
                'footprint_intersection_ha':inter(g,fp).area()/10000,'owner_records':'|'.join(sorted(owners.get(p,set()))),
                'land_use':'|'.join(landuse.labels(g,'LU_USE')),'land_use_labels':'|'.join(landuse.labels(g,'LU_DISPLAY')),
                'zoning':'|'.join(zoning.labels(g,'ZO_ZONE')),'zoning_labels':'|'.join(zoning.labels(g,'ZD_ZONE_NAME')),'control_status':'unknown_request_required'})
        good=0;airport_excluded=0
        for component in components:
            g=uni([grouped[p] for p in component]);gap=fp.difference(g).area();status='candidate' if gap<=RULE['parcel_coverage_gap_max_m2'] else 'incomplete_footprint_coverage'
            if unidentified_area>RULE['parcel_coverage_gap_max_m2']:status='unidentified_parcel_intersection'
            key=hashlib.sha256('|'.join(component).encode()).hexdigest()[:20];cid='pins_'+key
            if status=='candidate' and 'COM_AIRPORT' in set(landuse.labels(g,'LU_USE')):
                status='airport_land_use_excluded';airport_excluded+=1
            links.append({'window_id':wid,'area_ha':r['area_ha'],'combination_id':cid,'coverage_fraction':inter(g,fp).area()/den,'coverage_gap_m2':gap,'combination_status':status})
            if status!='candidate':continue
            good+=1
            if cid not in combos:
                combos[cid]={'combination_id':cid,'pins':'|'.join(component),'parcel_count':len(component),'union_area_ha':g.area()/10000,
                    'owner_record_count':len(set().union(*(owners.get(p,set()) for p in component))),
                    'land_use':'|'.join(landuse.labels(g,'LU_USE')),'land_use_labels':'|'.join(landuse.labels(g,'LU_DISPLAY')),
                    'zoning':'|'.join(zoning.labels(g,'ZO_ZONE')),'zoning_labels':'|'.join(zoning.labels(g,'ZD_ZONE_NAME')),
                    'control_status':'unknown_request_required','capacity_status':'unknown_request_required','permission_status':'not_determined',
                    'distance_power_m':power.nearest(g),'distance_substation_m':subst.nearest(g),'distance_reclaimed_pipe_m':pipe.nearest(g),
                    'service_fraction':service.clip(g).area()/g.area(),'reclaimed_service_fraction':reclaimed.clip(g).area()/g.area(),
                    'engineering_feasibility':'not_established'}
                combog[cid]=g
        r['candidate_combination_count']=good;r['parcel_status']='candidate_covered' if good else ('airport_land_use_excluded' if airport_excluded else ('parcel_identity_unresolved' if unidentified_area>RULE['parcel_coverage_gap_max_m2'] else 'coverage_or_contiguity_fail'))
        windowparcel.append({'window_id':wid,'area_ha':r['area_ha'],'parcel_count':len(hitpins),'connected_components':len(components),'coverage_fraction':cover,'candidate_combinations':good})
        if j%100==0:log('parcel_progress',processed=j,total=len(passes),unique_combinations=len(combos))
    priorities=[]
    for area in RULE['areas_ha']:
        pop=[r for r in passes if r['area_ha']==area and r.get('candidate_combination_count',0)>0]
        for heat in ['db_degree_hours_30','wb_degree_hours_21']:
            for wa in ['bws_score','bwd_score','drr_score']:
                for i in nondominated(pop,[heat,wa,'land_conversion_fraction']):
                    priorities.append({'area_ha':area,'heat_metric':heat,'water_metric':wa,'window_id':pop[i]['window_id'],
                                       'heat':pop[i][heat],'water':pop[i][wa],'land':pop[i]['land_conversion_fraction']})
        summary[str(area)]['parcel_covered_windows']=len(pop)
        summary[str(area)]['unique_combinations']=len({x['combination_id'] for x in links if x['area_ha']==area and x['combination_status']=='candidate'})
        writecsv(f'window_results_{area}ha.csv',[r for r in allrows if r['area_ha']==area])
    writecsv('parcel_results.csv',parcelrows,['window_id','area_ha','pin','parcel_area_ha','footprint_intersection_ha','owner_records','land_use','land_use_labels','zoning','zoning_labels','control_status'])
    writecsv('window_parcel_summary.csv',windowparcel,['window_id','area_ha','parcel_count','connected_components','coverage_fraction','candidate_combinations'])
    writecsv('candidate_parcel_combinations.csv',list(combos.values()),list(next(iter(combos.values())).keys()) if combos else ['combination_id','pins','parcel_count'])
    writecsv('window_combination_links.csv',links,['window_id','area_ha','combination_id','coverage_fraction','coverage_gap_m2','combination_status'])
    writecsv('pareto_priorities.csv',priorities,['area_ha','heat_metric','water_metric','window_id','heat','water','land'])
    writecsv('geometry_repairs.csv',REPAIR,['layer','file','source_id','before_area_m2','after_area_m2','delta_m2','valid_after'])
    writegeo('candidate_combinations',[(combog[cid],cid,'candidate',c['union_area_ha']) for cid,c in combos.items()])
    writegeo('candidate_windows',[(geoms[r['window_id']],r['window_id'],r['parcel_status'],r['area_ha']) for r in passes])
    (OUT/'layer_qa.json').write_text(json.dumps(LAYER_STATS,indent=2)+'\n')
    (OUT/'source_hashes.json').write_text(json.dumps(SOURCE_HASH,indent=2)+'\n')
    (OUT/'summary.json').write_text(json.dumps({'areas':summary,'unique_combinations':len(combos),'pareto_records':len(priorities),'elapsed_s':time.time()-START,'rules':RULE,'independent_verification':'pending'},indent=2)+'\n')
    log('complete',areas=summary,combinations=len(combos),pareto_records=len(priorities))

if __name__=='__main__':
    # All writers close synchronously. Avoid the bundled macOS SIP/Qt shutdown
    # crash, while preserving a nonzero exit and traceback for any calculation error.
    import traceback,sys
    try:main()
    except BaseException:
        traceback.print_exc();sys.stdout.flush();sys.stderr.flush();os._exit(1)
    sys.stdout.flush();sys.stderr.flush();os._exit(0)
