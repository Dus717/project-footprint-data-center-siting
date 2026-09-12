"""Diagnostics of frozen 50-ha metrics; never changes a screening decision."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
import argparse
p=argparse.ArgumentParser();p.add_argument('--metrics-root',type=Path,required=True);p.add_argument('--out',type=Path,default=Path('outputs/precision'));a=p.parse_args()
B=a.out;S=a.metrics_root
(B/'derived').mkdir(parents=True,exist_ok=True);(B/'qa').mkdir(exist_ok=True)
cols=['window_id','study_area','area_ha','bws_score','db_degree_hours_30','wb_degree_hours_21','land_conversion_fraction','water_fraction','wetland_fraction','dense_developed_fraction']
samples=[];frames=[];hashes={}
for area,n in [(10,115),(25,288),(50,576)]:
    errs=[];count=0
    for p in sorted((S/f'window_metrics_250m/area_ha={area}').glob('study_area=*/aspect_ratio=1/orientation=0/*.parquet')):
        d=pd.read_parquet(p,columns=cols)
        vals=d[['land_conversion_fraction','water_fraction','wetland_fraction','dense_developed_fraction']].to_numpy()*n
        errs.append(float(np.nanmax(np.abs(vals-np.rint(vals)))));count+=len(d)
        if area==50:
            flag=S/'screening_flags_250m'/p.relative_to(S/'window_metrics_250m')
            f=pd.read_parquet(flag,columns=['window_id','newbuild_baseline_retained'])
            d=d.merge(f,on='window_id',validate='one_to_one');frames.append(d[d.newbuild_baseline_retained])
        hashes[str(p.relative_to(S))]=hashlib.sha256(p.read_bytes()).hexdigest()
    cell=500000/576
    samples.append(dict(area_ha=area,sampled_cells=n,sampled_area_ha=n*cell/10000,area_error_percent=100*(n*cell/10000-area)/area,one_cell_fraction_percentage_points=100/n,max_fraction_lattice_error=max(errs),checked_windows=count))
pd.DataFrame(samples).to_csv(B/'derived/raster_sampling_audit.csv',index=False)
d=pd.concat(frames);d=d.dropna(subset=['bws_score','db_degree_hours_30','wb_degree_hours_21','land_conversion_fraction'])
report=[]
for heat in ['db_degree_hours_30','wb_degree_hours_21']:
    g=d.groupby([heat,'bws_score'],as_index=False).land_conversion_fraction.min()
    a=g[[heat,'bws_score','land_conversion_fraction']].to_numpy()
    # Exhaustive dominance on unique objective groups: exact, no heuristics.
    keep=np.array([not np.any(np.all(a<=x,axis=1)&np.any(a<x,axis=1)) for x in a])
    front=g[keep].rename(columns={'land_conversion_fraction':'group_min_land'})
    near=d.merge(front,on=[heat,'bws_score'],how='inner')
    near['gap_cells']=(near.land_conversion_fraction-near.group_min_land)*576
    exact=near[near.gap_cells.abs()<1e-7];one=near[near.gap_cells<=1.00001]
    report.append(dict(heat=heat,valid_land_retained=len(d),objective_groups=len(g),pareto_objective_groups=len(front),exact_windows=len(exact),within_one_cell_land_windows=len(one),extra_near_tie_windows=len(one)-len(exact),exact_study_areas='|'.join(sorted(exact.study_area.unique())),near_tie_study_areas='|'.join(sorted(one.study_area.unique()))))
pd.DataFrame(report).to_csv(B/'derived/pareto_resolution_diagnostic.csv',index=False)
(B/'qa/frozen_spatial_input_hashes.json').write_text(json.dumps(hashes,indent=2))
print(samples,report)
