"""Reproduce the descriptive inventory analysis from dated provider snapshots.

Both sources use the same Census county union for the contiguous 48 states and
DC. Coordinates are never moved. Datacente.rs coordinates are grouped at six
decimals; PeeringDB retains facility IDs. No statistical population inference.
"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
import geopandas as gpd

MARKETS=[('Northern Virginia',-77.4874,39.0438),('Dallas–Fort Worth',-96.9,32.9),('Chicago',-87.8,41.88),('Phoenix',-112.07,33.45),('Atlanta',-84.39,33.75),('Silicon Valley',-121.95,37.36),('Hillsboro–Portland',-122.99,45.52),('Columbus',-83.,39.96)]
def xyz(d):
    lon,lat=np.radians(d[['longitude','latitude']].to_numpy()).T
    return np.c_[np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]
def nearest(a,b):
    pa,pb=xyz(a),xyz(b)
    chord=np.concatenate([np.sqrt(((pa[k:k+128,None,:]-pb[None,:,:])**2).sum(axis=2).min(axis=1)) for k in range(0,len(pa),128)])
    return 6371.0088*2*np.arcsin(np.clip(chord/2,0,1))
def run(raw,out):
    out.mkdir(parents=True,exist_ok=True)
    county=gpd.read_file(raw/'cb_2025_us_county_500k.zip').to_crs(4326)
    county=county[~county.STATEFP.isin(['02','15','60','66','69','72','78'])]
    rows=[]
    for f in json.loads((raw/'datacente_rs_geo_world_20260912.json').read_text())['features']:
        p=f['properties']
        if str(p.get('country','')).strip().lower() not in ['us','usa','united states']:continue
        xy=(f.get('geometry') or {}).get('coordinates',[None,None])
        rows.append(dict(id=p.get('id'),name=p.get('name'),longitude=xy[0],latitude=xy[1]))
    dc=pd.DataFrame(rows);pb=pd.DataFrame(json.loads((raw/'peeringdb_facilities_us_20260912.json').read_text())['data'])
    pb=pb[pb.country.eq('US')][['id','name','longitude','latitude']].copy()
    frames={};audit=[];flow=[]
    for name,d in [('Datacente.rs',dc),('PeeringDB',pb)]:
        start=len(d)
        for k in ['longitude','latitude']:d[k]=pd.to_numeric(d[k],errors='coerce')
        d=d[d.longitude.between(-180,180)&d.latitude.between(-90,90)].copy();valid=len(d)
        d['coord_key']=d.longitude.round(6).astype(str)+'_'+d.latitude.round(6).astype(str)
        if name=='Datacente.rs':d=d.drop_duplicates('coord_key').copy()
        grouped=len(d)
        pts=gpd.GeoDataFrame(d,geometry=gpd.points_from_xy(d.longitude,d.latitude),crs=4326)
        joined=gpd.sjoin(pts,county[['GEOID','NAME','STATE_NAME','STUSPS','geometry']],how='left',predicate='intersects')
        assert not joined.index.duplicated().any(),'Ambiguous county assignment requires explicit review'
        joined['included']=joined.GEOID.notna()
        # No geographic snapping: the audit includes every excluded record.
        for r in joined[~joined.included].itertuples():
            audit.append(dict(source=name,id=r.id,name=r.name,longitude=r.longitude,latitude=r.latitude,decision='outside contiguous-US county union; excluded, coordinate unchanged'))
        included=pd.DataFrame(joined[joined.included].drop(columns=['geometry','index_right','included']))
        frames[name]=included
        included.to_csv(out/('datacente_locations.csv' if name=='Datacente.rs' else 'peeringdb_facilities.csv'),index=False)
        flow.append(dict(source=name,country_label_records=start,valid_coordinates=valid,after_coordinate_grouping=grouped,included_conus=len(included),outside_conus=grouped-len(included)))
    dc,pb=frames.values()
    state=dc.groupby(['STUSPS','STATE_NAME']).size().rename('n').reset_index().sort_values(['n','STATE_NAME'],ascending=[False,True])
    counties=dc.groupby(['GEOID','NAME','STATE_NAME']).size().rename('n').reset_index().sort_values(['n','GEOID'],ascending=[False,True])
    state.to_csv(out/'state_counts.csv',index=False);counties.to_csv(out/'county_counts.csv',index=False)
    pd.DataFrame(audit).to_csv(out/'excluded_coordinates_private.csv',index=False)
    pd.DataFrame(flow).to_csv(out/'inventory_flow.csv',index=False)
    markets=[]
    for name,lon,lat in MARKETS:
        center=pd.DataFrame([dict(longitude=lon,latitude=lat)])
        markets.append(dict(market=name,datacente_locations=int((nearest(dc,center)<=50).sum()),peeringdb_facilities=int((nearest(pb,center)<=50).sum())))
    pd.DataFrame(markets).to_csv(out/'market_counts.csv',index=False)
    nn=[]
    for source,a,b in [('Datacente.rs → PeeringDB',dc,pb),('PeeringDB → Datacente.rs',pb,dc)]:
        distances=nearest(a,b)
        for km in [1,5,10,25]:nn.append(dict(direction=source,threshold_km=km,numerator=int((distances<=km).sum()),denominator=len(a),percent=100*(distances<=km).mean()))
    pd.DataFrame(nn).to_csv(out/'nearest_neighbour_summary.csv',index=False)
    report=dict(datacente_n=len(dc),peeringdb_n=len(pb),top10_states_percent=100*state.head(10).n.sum()/len(dc),top10_counties_percent=100*counties.head(10).n.sum()/len(dc),market_counts=markets,flow=flow,
        geographic_rule='Point intersects 2025 Census 1:500,000 county/county-equivalent polygons in the contiguous 48 states and DC; identical for both sources; no snapping.',
        sources_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [raw/'datacente_rs_geo_world_20260912.json',raw/'peeringdb_facilities_us_20260912.json',raw/'cb_2025_us_county_500k.zip']})
    (out/'inventory_summary.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--raw',type=Path,default=Path('raw'));p.add_argument('--out',type=Path,default=Path('derived'));a=p.parse_args();run(a.raw,a.out)
