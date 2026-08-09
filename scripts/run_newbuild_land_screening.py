#!/usr/bin/env python3
"""New-build and brownfield land screening for 10, 25 and 50 ha test footprints."""
from __future__ import annotations
import importlib.util, json, math, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import rasterio
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt, label
from shapely import from_wkb
from numba import njit

ROOT=Path(__file__).resolve().parents[1]; STUDY=ROOT
BASE_SCRIPT=STUDY/"scripts"/"run_continuous_environmental_screening_v6.py"
BASE_RESULTS=STUDY/"results"/"continuous_screening_v7"
RESULTS=STUDY/"results"/"newbuild_screening_v1"; TABLES=RESULTS/"tables"; SPATIAL=RESULTS/"spatial"
CACHE=ROOT/"data"/"site_selection"/"cache"/"continuous_screening_v5"
BUILDINGS=ROOT/"data"/"site_selection"/"context_v1"/"microsoft_buildings_2026_02_03"
ROADS=ROOT/"data"/"site_selection"/"context_v1"/"raw"
RASTER_CACHE=ROOT/"data"/"site_selection"/"cache"/"newbuild_screening_v1"
AREAS=[10.0,25.0,50.0]
# Candidate-center spacing is fixed across all project-area scenarios.  The
# 250 m lattice is required so the 10 ha (approximately 316 m square)
# scenario is sampled as a near-continuous search rather than inheriting the
# coarser legacy 500 m lattice.
CANDIDATE_SPACING_M=250.0
SHAPES=[(1,0),(1,45),(2,0),(2,45),(2,90),(3,0),(3,45),(3,90)]
PROFILES={
 "strict":dict(water=.02,wetland=.02,slope=5,dense=.05,building=.005,road_buffer=30,continuity=.90),
 "baseline":dict(water=.05,wetland=.05,slope=10,dense=.10,building=.02,road_buffer=20,continuity=.80),
 "relaxed":dict(water=.10,wetland=.10,slope=15,dense=.20,building=.05,road_buffer=10,continuity=.70),
}
BROWNFIELD={
 "strict":dict(water=.02,wetland=.02,slope=5,dense=.50,building=.10,road_buffer=30,continuity=.80),
 "baseline":dict(water=.05,wetland=.05,slope=10,dense=.70,building=.20,road_buffer=20,continuity=.70),
 "relaxed":dict(water=.10,wetland=.10,slope=15,dense=.90,building=.40,road_buffer=10,continuity=.60),
}

def module():
 spec=importlib.util.spec_from_file_location("base",BASE_SCRIPT); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
def slug(s):return s.lower().replace(" ","_").replace("-","_")

def offsets(area,aspect,angle,pixel):
 n=round(area*10000/pixel**2); long=math.sqrt(area*10000*aspect); short=math.sqrt(area*10000/aspect)
 rad=math.ceil(math.hypot(long,short)/(2*pixel))+2
 dr,dc=np.meshgrid(np.arange(-rad,rad+1),np.arange(-rad,rad+1),indexing="ij")
 x=(dc+.5)*pixel;y=-(dr+.5)*pixel;a=math.radians(angle)
 u=x*math.cos(a)+y*math.sin(a);v=-x*math.sin(a)+y*math.cos(a)
 norm=np.maximum(abs(u)/(long/2),abs(v)/(short/2)); order=np.lexsort((dc.ravel(),dr.ravel(),norm.ravel()))[:n]
 return dr.ravel()[order],dc.ravel()[order]

def centers(m,market,cx,cy,transform,area,aspect):
 half=math.sqrt(area*10000*(aspect+1/aspect))/2; radius=m.SEARCH_RADIUS_M-half; mi=math.floor(radius/CANDIDATE_SPACING_M)
 rows=[]; to4326=m.Transformer.from_crs(5070,4326,always_xy=True)
 for ix in range(-mi,mi+1):
  dx=ix*CANDIDATE_SPACING_M; my=math.floor(math.sqrt(max(radius**2-dx**2,0))/CANDIDATE_SPACING_M)
  for iy in range(-my,my+1):
   x=cx+dx;y=cy+iy*CANDIDATE_SPACING_M;r,c=rasterio.transform.rowcol(transform,x,y);lon,lat=to4326.transform(x,y)
   rows.append({"record_key":f"window::{market}::{ix:+04d}_{iy:+04d}","market":market,"grid_ix":ix,"grid_iy":iy,
    "x_5070":x,"y_5070":y,"longitude":lon,"latitude":lat,"distance_to_market_km":math.hypot(dx,iy*CANDIDATE_SPACING_M)/1000,
    "raster_row":r,"raster_col":c})
 return pd.DataFrame(rows)

def building_arrays(m,market,shape_,transform):
 path=RASTER_CACHE/f"{slug(market)}_building_arrays.npz"
 if path.exists():
  z=np.load(path);return z["area"],z["count"],z["mask"]
 area=np.zeros(shape_,np.float32);count=np.zeros(shape_,np.uint16);mask=np.zeros(shape_,np.uint8)
 files=sorted((BUILDINGS/slug(market)).glob("*.parquet"))
 for p in files:
  t=pq.read_table(p,columns=["geometry_wkb"]); gs=gpd.GeoSeries(from_wkb(t["geometry_wkb"].to_pylist()),crs=4326).to_crs(5070)
  gs=gs[~gs.is_empty&gs.notna()]
  cent=gs.centroid; rr,cc=rasterio.transform.rowcol(transform,cent.x.to_numpy(),cent.y.to_numpy());rr=np.asarray(rr);cc=np.asarray(cc)
  ok=(rr>=0)&(rr<shape_[0])&(cc>=0)&(cc<shape_[1]);np.add.at(area,(rr[ok],cc[ok]),gs.area.to_numpy()[ok]);np.add.at(count,(rr[ok],cc[ok]),1)
  mask|=rasterize(((g,1) for g in gs),out_shape=shape_,transform=transform,fill=0,all_touched=True,dtype="uint8")
 np.savez_compressed(path,area=area,count=count,mask=mask);return area,count,mask

def road_arrays(m,market,shape_,transform):
 lines=[]
 for kind in ("controlled_access_highway","secondary_highway"):
  p=ROADS/kind/f"{slug(market)}.geojson"
  if p.exists(): lines.extend(gpd.read_file(p).to_crs(5070).geometry.dropna().tolist())
 line=rasterize(((g,1) for g in lines),out_shape=shape_,transform=transform,fill=0,all_touched=True,dtype="uint8")
 buffered={k:rasterize(((g.buffer(v["road_buffer"]),1) for g in lines),out_shape=shape_,transform=transform,fill=0,all_touched=True,dtype="uint8") for k,v in PROFILES.items()}
 return line,buffered

def load_layers(m,market):
 s=slug(market)
 with rasterio.open(CACHE/f"{s}_nlcd.tif") as src:nlcd=src.read(1);transform=src.transform
 with rasterio.open(CACHE/f"{s}_dem.tif") as src:dem=src.read(1).astype(np.float32)
 valid=np.isfinite(dem)&(dem>-1000)&(dem<10000)
 if not valid.all():dem=dem[tuple(distance_transform_edt(~valid,return_distances=False,return_indices=True))]
 dy,dx=np.gradient(dem,m.PIXEL_SIZE_M,m.PIXEL_SIZE_M);slope=100*np.sqrt(dx**2+dy**2)
 pad=gpd.read_file(CACHE/f"{s}_padus.geojson").to_crs(5070);protected=rasterize(((g,1) for g in pad.geometry.dropna()),out_shape=nlcd.shape,transform=transform,fill=0,all_touched=True,dtype="uint8")
 ba,bc,bm=building_arrays(m,market,nlcd.shape,transform);road,roadbuf=road_arrays(m,market,nlcd.shape,transform)
 return dict(nlcd=nlcd,transform=transform,slope=slope,protected=protected,building_area=ba,building_count=bc,building_mask=bm,road=road,roadbuf=roadbuf)

def sums(group,array,dr,dc,chunk=512,mean=False):
 out=np.full(len(group),np.nan,np.float32);r=group.raster_row.to_numpy(int);c=group.raster_col.to_numpy(int)
 for a in range(0,len(group),chunk):
  b=min(a+chunk,len(group));v=array[r[a:b,None]+dr,c[a:b,None]+dc]
  out[a:b]=v.mean(1) if mean else v.sum(1)
 return out

@njit(cache=True,nogil=True)
def _largest_components(available,rows,cols,dr,dc):
 out=np.zeros(len(rows),np.int32);r0=dr.min();r1=dr.max();c0=dc.min();c1=dc.max();h=r1-r0+1;w=c1-c0+1
 footprint_index=np.full((h,w),-1,np.int32)
 for k in range(len(dr)):
  footprint_index[dr[k]-r0,dc[k]-c0]=k
 neighbors=np.full((len(dr),8),-1,np.int32)
 for k in range(len(dr)):
  row=dr[k]-r0;col=dc[k]-c0;neighbor_n=0
  for row_delta in range(-1,2):
   for col_delta in range(-1,2):
    if row_delta==0 and col_delta==0:continue
    neighbor_row=row+row_delta;neighbor_col=col+col_delta
    if 0<=neighbor_row<h and 0<=neighbor_col<w:
     neighbor=footprint_index[neighbor_row,neighbor_col]
     if neighbor>=0:
      neighbors[k,neighbor_n]=neighbor;neighbor_n+=1
 state=np.empty(len(dr),np.uint8);queue=np.empty(len(dr),np.int32)
 for i in range(len(rows)):
  available_n=0
  for k in range(len(dr)):
   if available[rows[i]+dr[k],cols[i]+dc[k]]:
    state[k]=1;available_n+=1
   else:state[k]=0
  if available_n==len(dr):
   out[i]=len(dr)
   continue
  best=0
  for k in range(len(dr)):
   if state[k]!=1:continue
   head=0;tail=1;queue[0]=k;state[k]=2;size=0
   while head<tail:
    node=queue[head];head+=1;size+=1
    for neighbor_index in range(8):
     neighbor=neighbors[node,neighbor_index]
     if neighbor>=0 and state[neighbor]==1:
      state[neighbor]=2;queue[tail]=neighbor;tail+=1
   if size>best:best=size
  out[i]=best
 return out

def continuity(group,available,dr,dc,pixel):
 available=available.astype(np.bool_);rows=group.raster_row.to_numpy(np.int32);cols=group.raster_col.to_numpy(np.int32);dr=dr.astype(np.int32);dc=dc.astype(np.int32)
 if len(rows)==0:return np.empty(0,np.float32)
 _largest_components(available,rows[:1],cols[:1],dr,dc)
 worker_n=min(16,max(1,len(rows)//4096));bounds=np.linspace(0,len(rows),worker_n+1,dtype=np.int64)
 with ThreadPoolExecutor(max_workers=worker_n) as pool:
  futures=[pool.submit(_largest_components,available,rows[bounds[i]:bounds[i+1]],cols[bounds[i]:bounds[i+1]],dr,dc) for i in range(worker_n)]
  cells=np.concatenate([future.result() for future in futures])
 return cells.astype(np.float32)*pixel**2/10000

def parameter_ledger():
 rows=[]
 for scenario,profiles in (("newbuild",PROFILES),("brownfield",BROWNFIELD)):
  for p,v in profiles.items():
   for k,val in v.items(): rows.append({"scenario":scenario,"profile":p,"parameter":k,"value":val,
    "evidence_class":"analysis assumption","basis":"No uniform project-scale threshold identified; bracketed for sensitivity analysis"})
 pd.DataFrame(rows).to_csv(TABLES/"table_land_screening_parameters_v1.csv",index=False,encoding="utf-8-sig")

def main():
 m=module();TABLES.mkdir(parents=True,exist_ok=True);SPATIAL.mkdir(parents=True,exist_ok=True);RASTER_CACHE.mkdir(parents=True,exist_ok=True);parameter_ledger()
 base=pd.read_csv(BASE_RESULTS/"tables"/"source_overlapping_window_metrics.csv",low_memory=False)
 climate_cols=[c for c in base.columns if c.startswith(("db_","wb_"))]
 summary=[]
 for market,lon,lat in m.MARKETS:
  print("layers",market,flush=True);L=load_layers(m,market);cx,cy=m.Transformer.from_crs(4326,5070,always_xy=True).transform(lon,lat)
  common=base[base.market==market].iloc[0]; attrs={c:common[c] for c in climate_cols};
  for c in ["bws_score","bwd_score","drr_score"]:attrs[c]=common[c]
  window_records=[];failure_records=[]
  for area in AREAS:
   for aspect,angle in SHAPES:
    dr,dc=offsets(area,aspect,angle,m.PIXEL_SIZE_M);g=centers(m,market,cx,cy,L["transform"],area,aspect)
    # Keep only centers whose complete rasterized footprint lies inside the
    # market analysis raster.  This becomes material at the 250 m lattice
    # because edge centers are sampled more densely than in the legacy 500 m
    # run.
    h,w=L["nlcd"].shape
    rr=g.raster_row.to_numpy(); cc=g.raster_col.to_numpy()
    inside=(rr+int(dr.min())>=0)&(rr+int(dr.max())<h)&(cc+int(dc.min())>=0)&(cc+int(dc.max())<w)
    g=g.loc[inside].reset_index(drop=True)
    g["candidate_spacing_m"]=CANDIDATE_SPACING_M
    for k,v in attrs.items():g[k]=v
    n=len(dr);cell=m.PIXEL_SIZE_M**2
    g["water_fraction"]=sums(g,L["nlcd"]==11,dr,dc,mean=True);g["wetland_fraction"]=sums(g,np.isin(L["nlcd"],[90,95]),dr,dc,mean=True)
    g["protected_fraction"]=sums(g,L["protected"],dr,dc,mean=True);g["mean_slope_percent"]=sums(g,L["slope"],dr,dc,mean=True)
    g["dense_developed_fraction"]=sums(g,np.isin(L["nlcd"],[23,24]),dr,dc,mean=True)
    g["building_area_ha"]=sums(g,L["building_area"],dr,dc)/10000;g["building_count"]=sums(g,L["building_count"],dr,dc)
    g["building_fraction"]=g.building_area_ha/area;g["major_road_crossing"]=sums(g,L["road"],dr,dc)>0
    g["land_conversion_fraction"]=1-sums(g,np.isin(L["nlcd"],[21,22,23,24,31]),dr,dc,mean=True)
    for scenario,profiles in (("newbuild",PROFILES),("brownfield",BROWNFIELD)):
     for profile,v in profiles.items():
      natural=(L["nlcd"]==11)|np.isin(L["nlcd"],[90,95])|(L["protected"]>0)|(L["roadbuf"][profile]>0)
      available=~natural if scenario=="brownfield" else ~(natural|(L["building_mask"]>0))
      basic=(g.water_fraction<=v["water"])&(g.wetland_fraction<=v["wetland"])&(g.protected_fraction==0)&(g.mean_slope_percent<=v["slope"])&(g.dense_developed_fraction<=v["dense"])&(g.building_fraction<=v["building"])&(~g.major_road_crossing)
      cont=np.zeros(len(g),np.float32);idx=np.flatnonzero(basic.to_numpy())
      if len(idx):cont[idx]=continuity(g.iloc[idx],available,dr,dc,m.PIXEL_SIZE_M)
      retained=basic&(cont>=area*v["continuity"])
      prefix=f"{scenario}_{profile}"
      g[f"{prefix}_basic_retained"]=basic.to_numpy()
      g[f"{prefix}_max_contiguous_ha"]=cont
      g[f"{prefix}_retained"]=retained.to_numpy()
      checks={
       "water":g.water_fraction<=v["water"],"wetland":g.wetland_fraction<=v["wetland"],
       "protected":g.protected_fraction==0,"slope":g.mean_slope_percent<=v["slope"],
       "dense_developed":g.dense_developed_fraction<=v["dense"],"building":g.building_fraction<=v["building"],
       "major_road":~g.major_road_crossing,
      }
      failure_records.extend({"study_area":market,"area_ha":area,"aspect_ratio":aspect,"orientation":angle,
       "land_scenario":scenario,"profile":profile,"candidate_spacing_m":CANDIDATE_SPACING_M,
       "condition":name,"tested_n":len(g),"failed_n":int((~ok).sum()),"failed_pct":float((~ok).mean()*100)}
       for name,ok in checks.items())
      failure_records.append({"study_area":market,"area_ha":area,"aspect_ratio":aspect,"orientation":angle,
       "land_scenario":scenario,"profile":profile,"candidate_spacing_m":CANDIDATE_SPACING_M,
       "condition":"continuity","tested_n":int(basic.sum()),"failed_n":int((basic&(cont<area*v["continuity"])).sum()),
       "failed_pct":float((basic&(cont<area*v["continuity"])).sum()/max(int(basic.sum()),1)*100)})
      for scenario_name,clim in (("dry_bulb","db_degree_hours_30"),("wet_bulb","wb_degree_hours_21")):
       summary.append({"study_area":market,"area_ha":area,"aspect_ratio":aspect,"orientation":angle,"land_scenario":scenario,"profile":profile,"climate_scenario":scenario_name,"candidate_spacing_m":CANDIDATE_SPACING_M,"tested_n":len(g),"basic_retained_n":int(basic.sum()),"retained_n":int(retained.sum()),"pareto_n":np.nan})
     g["area_ha"]=area;g["aspect_ratio"]=aspect;g["orientation"]=angle
     window_records.append(g)
    print("done",market,area,aspect,angle,flush=True)
  pd.DataFrame(summary).to_csv(TABLES/"table_screening_summary_v1.partial.csv",index=False,encoding="utf-8-sig")
  if window_records:
   pd.concat(window_records,ignore_index=True).to_parquet(TABLES/f"window_land_metrics_250m_{slug(market)}_v2.parquet",index=False,compression="zstd")
  pd.DataFrame(failure_records).to_csv(TABLES/f"failure_audit_{slug(market)}_v2.csv",index=False,encoding="utf-8-sig")
 pd.DataFrame(summary).to_csv(TABLES/"table_screening_summary_v1.csv",index=False,encoding="utf-8-sig")

if __name__=="__main__":main()
