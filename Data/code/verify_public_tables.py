"""Recompute main reported values from the complete release in place, without network access.
Run from Data/code with NumPy and pandas. Input tables are read-only.
"""
from pathlib import Path
import numpy as np, pandas as pd
base=Path(__file__).resolve().parents[1]
def table(k,**kw):
    f=base/(k+'.csv')
    if not f.exists():f=f.with_suffix('.csv.gz')
    return pd.read_csv(f, **kw)
def fd(k): return table('field_data/'+k)
def fig(k): return table('figure_data/'+k)
def mean(x,a):return (x*a).sum()/a.sum()
print('pandas',pd.__version__,'NumPy',np.__version__)
g=table('orientation_and_P_factor_0p25deg')
a=g.area_with_clear_axis_ha
w=g.hillslope_cropland_ha
print('Grid cells, fields and ha, eligible fields and ha',len(g),g.hillslope_fields.sum(),w.sum(),g.fields_with_clear_axis.sum(),a.sum())
print('Area-weighted A, share within 30 deg, P',mean(g.A,a),mean(g.share_theta_below_30,a),mean(g.P_present_rows,w))
for ha in [0,50]:
    q=g.P_present_rows[w>=ha]
    print('Grid: ha >=',ha,len(q),'in [0.84,0.89]',q.between(.84,.89).sum(),q.between(.84,.89).mean(),'p05, p95',q.quantile([.05,.95]).values)
a=fig('Fig3a')
print('Fig3a: total, <=30',a.share_of_area.sum(),a.loc[a.theta_to<=30,'share_of_area'].sum())
g=fd('rows_in_photographs')
v=g.row_direction_accepted==1
print('Photographs n, accepted, accepted elongated, regions',len(g),v.sum(),(v&(g.elongation>=1.5)).sum(),g.region.nunique())
def angle(x,y):return abs((x-y+90)%180-90)
g=fd('france_rows_by_hand')
v=g[g.row_direction_accepted==1]
x=angle(v.row_azimuth_detected,v.row_azimuth_by_hand)
print('France n, usable, median error, below 15 deg',len(g),len(v),np.median(x),(x<15).mean())
u=fd('united_states_rows')
x=u.fall_line_azimuth%90
u['bin']=np.digitize(np.minimum(x,90-x),[15,30])
print('US n, states, blocks, straight, added curved, classifiable',len(u),u.state.nunique(),u.block.nunique(),u.row_azimuth.count(),u.curved_rows_along_contour.sum(),u.worked_on_contour.count())
print('US area <0.4, >=40 (recomputed polygon areas):',(u.area_ha<.4).sum(),(u.area_ha>=40).sum())
print(u.groupby('land_division').agg({'state':'nunique','worked_on_contour':'count'}).to_string())
t=u.groupby(['land_division','bin']).worked_on_contour.agg(['size','count','sum'])
t['rate']=t['sum']/t['count']
t['low']=t['sum']/t['size']
t['high']=(t['sum']+t['size']-t['count'])/t['size']
print('Angular bins 0,1,2. Extreme bounds, not confidence limits.');print(t.round(6).to_string())
A,B,C,D=[t.loc[(s,i)] for s in ['rectangular survey','irregular division'] for i in (0,2)]
print('US difference of contrasts and worst-case bounds',A.rate-B.rate-C.rate+D.rate,A.low-B.high-C.high+D.low,A.high-B.low-C.low+D.high)
bl=pd.factorize(u.block)[0]
m=bl.max()+1
W=np.random.default_rng(5).multinomial(m,np.ones(m)/m,size=2000)
def boot(s,i):
    v=u.worked_on_contour
    k=(u.land_division==s)&(u.bin==i)&v.notna()
    den=W@np.bincount(bl[k],minlength=m)
    num=W@np.bincount(bl[k],v[k],minlength=m)
    return num/np.maximum(den,1e-9)
Z=[boot(s,i) for s in ['rectangular survey','irregular division'] for i in (0,2)]
print('US block bootstrap, 2000 draws, 2.5/97.5 pct (4 proportions, contrast difference)')
for v in Z+[Z[0]-Z[1]-Z[2]+Z[3]]:print(np.percentile(v,[2.5,97.5]))
t=table('code/us_curve_sortings')
a=t.first_sorting=='curved along the contour';b=t.second_sorting=='curved along the contour'
po=(a==b).mean();pe=a.mean()*b.mean()+(1-a.mean())*(1-b.mean())
print('Two rating rounds: n, positive in each, exact 3 categories, agree binary, kappa',len(t),a.sum(),b.sum(),(t.first_sorting==t.second_sorting).sum(),(a==b).sum(),(po-pe)/(1-pe))
v=fd('four_states_early_and_late').dropna(subset=['early_curved_rows','late_curved_rows'])
print('Early and late, n and prevalence',len(v),v.early_curved_rows.mean(),v.late_curved_rows.mean())
r=fd('fields_and_roads')
def aligned(x):return np.minimum(x,90-x)<15
for dist in [500,30]:
    v=r[r.distance_to_road_m<dist]
    print('Road distance <',dist,'n, road alignment, contour alignment',len(v),aligned(angle(v.long_axis_azimuth,v.road_azimuth)).mean(),aligned(angle(v.long_axis_azimuth,v.fall_line_azimuth)).mean())
del r,v
s3=fig('FigS3')
eu=s3[~s3.region.isin(['Romania','Japan'])]
print('European comparison outside Romania',len(eu),eu.A_official_parcels.corr(eu.A_global_field_map))
assert len(eu)==7707
area_sum=long_sum=0.
k=['P_present','P_contour','P_best_straight','P_present_long_slopes','P_contour_long_slopes']
total=0.; S=pd.Series(0.,index=k);blocks=set();N=0;Nc=0;Ne=0
for g in table('field_data/soil_loss_by_field',chunksize=60000):
    ar=g.sampling_weight*g.area_ha
    area_sum+=ar.sum()
    lc=np.interp(g.slope_percent,[0,1.5,4,7,10.5,14.5,18.5,23,100],[122,122,91,61,37,24,18,15,15])
    long_sum+=ar[g.slope_length_m>lc].sum()
    w=ar*g.soil_loss_downslope_t_ha_yr
    N+=len(g);blocks.update(g.block.unique());S+=g[k].multiply(w,axis=0).sum();total+=w.sum()
    Nc+=(g.elongation>=1.50).sum();Ne+=(g.elongation==1.50).sum()
P=S/total
print('Area beyond critical length',long_sum/area_sum)
assert N==1126739 and len(blocks)==1120
assert abs(1/P.P_present-1-.13086049)<1e-6
print('Soil loss n, blocks, rounded elongation >=1.50 and ==1.50',N,len(blocks),Nc,Ne)
print('Weighted P\n'+P.to_string())
print('Overestimation, underestimation, protection, best straight protection',1/P.P_present-1,1-P.P_contour/P.P_present,(1-P.P_present)/(1-P.P_contour),(1-P.P_best_straight)/(1-P.P_contour))
print('After slope-length correction, overestimation, underestimation',1/P.P_present_long_slopes-1,1-P.P_contour_long_slopes/P.P_present_long_slopes)
t=fig('Table3_fields')
a=t.sampling_weight*t.ha;w=a*t.soil_loss_downslope_rows_t_per_ha
grass=mean(t.share_of_strips,a)
print('Table 3 n, grass share',len(t),grass)
for label in ('one_contour','each_strip'):
    cut=1-mean(t['relative_loss_'+label],w)/mean(t.relative_loss_present_rows,w)
    time=mean(t['relative_time_'+label],a)/mean(t.relative_time_present_rows,a)-1
    print(label,'reduction, time increment, increment per cropped ha',cut,time,(1+time)/(1-grass if label=='each_strip' else 1)-1)




assert abs(cut-.24283960)<1e-6 and abs(time-.02646245)<1e-6
assert len(t)==3465 and len(u)==4500 and u.worked_on_contour.count()==3772
assert u.state.nunique()==42 and len(Z[0])==2000
pairs=table('sensitivity/paired_cells')
x=pairs.merge(table('orientation_and_P_factor_0p25deg'),on=['lon','lat'],validate='1:1')
assert len(x)==12 and (x.archived_n==x.hillslope_fields).all() and (x.archived_n==x.overview_n).all()
assert (x.native_n==x.overview_n+x.gained-x.lost).all()
print('Two-way screen, candidate fields, losses, gains',x.candidates.sum(),x.lost.sum(),x.gained.sum())
for label in ('overview','native'):
    area=x[label+'_axis_ha']
    print(label, x[label+'_n'].sum(),mean(x[label+'_A'],area),mean(x[label+'_within30'],area))
print('Largest absolute within-cell shift in 30-degree share',abs(x.overview_within30-x.native_within30).max())
print('All numerical assertions passed')

