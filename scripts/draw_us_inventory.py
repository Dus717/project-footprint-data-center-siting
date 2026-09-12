"""Regenerate Figure 1 from locally restored dated inventory outputs."""
from pathlib import Path
import geopandas as gpd,pandas as pd,numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import argparse
p=argparse.ArgumentParser();p.add_argument('--derived',type=Path,required=True);p.add_argument('--counties',type=Path,required=True);p.add_argument('--out',type=Path,default=Path('outputs/figures'));args=p.parse_args();O=args.out;O.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6})
def save(fig,name):
    fig.savefig(O/f'{name}.png',dpi=600,facecolor='white')
    fig.savefig(O/f'{name}.pdf',dpi=600,facecolor='white')
    fig.savefig(O/f'{name}.svg',dpi=600,facecolor='white')
    fig.savefig(O/f'{name}.tiff',dpi=600,facecolor='white')
    plt.close(fig)
dc=pd.read_csv(args.derived/'datacente_locations.csv');pb=pd.read_csv(args.derived/'peeringdb_facilities.csv')
county=gpd.read_file(args.counties);county=county[~county.STATEFP.isin(['02','15','60','66','69','72','78'])].to_crs(5070)
fig=plt.figure(figsize=(7.2047244,6.6));a=fig.add_axes([.015,.34,.975,.62])
county.plot(ax=a,facecolor='#f3f5f4',edgecolor='#c4cdd0',linewidth=.14);county.dissolve('STATEFP').boundary.plot(ax=a,color='#819297',linewidth=.45)
for d,c,mk,label in [(dc,'#216785','o','Datacente.rs'),(pb,'#bc8030','+','PeeringDB')]:
    pts=gpd.GeoSeries(gpd.points_from_xy(d.longitude,d.latitude),crs=4326).to_crs(5070)
    a.scatter(pts.x,pts.y,c=c,marker=mk,s=4.2 if mk=='o' else 7,linewidths=.45,alpha=.72,label=label,rasterized=True,zorder=3)
a.set(xlim=(-2420000,2260000),ylim=(160000,3300000));a.set_axis_off()
fig.text(.03,.985,'a  Data-center locations in the contiguous US',va='top',fontweight='bold',fontsize=9)
a.legend(loc='lower left',bbox_to_anchor=(.012,-.045),ncol=2,markerscale=1.6,frameon=False,fontsize=7.5)
b=fig.add_axes([.16,.065,.285,.225]);c=fig.add_axes([.735,.065,.25,.225])
st=pd.read_csv(args.derived/'state_counts.csv').head(10);y=np.arange(10);b.barh(y,st.n,color='#216785',height=.65);b.set_yticks(y,st.STATE_NAME);b.invert_yaxis();b.set(xlim=(0,265),xlabel='Unique coordinate locations');b.set_xticks([0,100,200])
for yy,n in zip(y,st.n):b.text(n+4,yy,str(n),va='center',fontsize=7)
b.set_title('b  Top 10 states',loc='left',fontweight='bold',pad=7)
m=pd.read_csv(args.derived/'market_counts.csv').sort_values('datacente_locations',ascending=False);y=np.arange(8)
c.barh(y-.17,m.datacente_locations,height=.34,color='#216785');c.barh(y+.17,m.peeringdb_facilities,height=.34,color='#bc8030');c.set_yticks(y,m.market);c.invert_yaxis();c.set(xlim=(0,120),xlabel='Locations / facilities');c.set_xticks([0,40,80,120]);c.set_title('c  Study areas',loc='left',fontweight='bold',pad=7)
for ax in [b,c]:ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=4,labelsize=7);ax.grid(axis='x',color='#e3e7e9',lw=.4);ax.set_axisbelow(True)
save(fig,'Fig1')

