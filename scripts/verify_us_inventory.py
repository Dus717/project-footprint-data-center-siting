"""Independent aggregate consistency checks for the corrected inventory extension."""
from pathlib import Path
import json
import pandas as pd
P=Path(__file__).resolve().parents[1]/'data/derived/us_inventory_v2'
s=pd.read_csv(P/'state_counts.csv');c=pd.read_csv(P/'county_counts.csv',dtype={'GEOID':str});m=pd.read_csv(P/'market_counts.csv');f=pd.read_csv(P/'inventory_flow.csv');nn=pd.read_csv(P/'nearest_neighbour_summary.csv');j=json.loads((P/'inventory_summary.json').read_text())
assert s.n.sum()==c.n.sum()==j['datacente_n']==1870
assert c.GEOID.str.fullmatch(r'\d{5}').all() and c.GEOID.is_unique
assert c.groupby('STATE_NAME').n.sum().to_dict()==s.set_index('STATE_NAME').n.to_dict()
assert f.set_index('source').included_conus.to_dict()=={'Datacente.rs':1870,'PeeringDB':1341}
assert m.datacente_locations.sum()==550 and m.peeringdb_facilities.sum()==382
assert ((nn.percent-100*nn.numerator/nn.denominator).abs()<1e-9).all()
assert sorted(nn.denominator.unique())==[1341,1870]
assert abs(j['top10_states_percent']-100*s.nlargest(10,'n').n.sum()/1870)<1e-9
assert abs(j['top10_counties_percent']-100*c.nlargest(10,'n').n.sum()/1870)<1e-9
design=pd.read_csv(P/'scenario_manifest.csv');assert len(design)==360 and not design.duplicated().any()
assert len(design[['area_ha','aspect_ratio','orientation_deg']].drop_duplicates())==10
q=pd.read_csv(P/'pareto_resolution_diagnostic.csv');assert q.exact_windows.tolist()==[58,2] and q.within_one_cell_land_windows.tolist()==[72,4]
assert q.exact_study_areas.equals(q.near_tie_study_areas)
r=pd.read_csv(P/'raster_sampling_audit.csv');assert r.sampled_cells.tolist()==[115,288,576] and r.max_fraction_lattice_error.max()<1e-4
assert len(pd.read_csv(P/'candidate_land_use_audit.csv'))==16
print('PASS: common geographic denominators, FIPS aggregation, proximity ratios, 360 scenarios, sampling denominators and near-tie diagnostics.')
