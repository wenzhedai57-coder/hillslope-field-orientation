"""Recompute sensitivity estimates from the released CSVs and WorldCover screens.

Usage: python worldcover_summary.py  (from Data/code in a full data release).
All ratios are on a unit scale. Intervals are paired percentile block bootstraps
with the released field measures and modeled P values held fixed.
"""
from pathlib import Path
import argparse
import hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from worldcover_check import TABLES


def source(base,name):
    f=base/TABLES[name][0]
    if not f.exists(): f=f.parent/(f.name+'.gz')
    return pd.read_csv(f,float_precision='round_trip')


def blocks(soil,paths):
    # Entry in the erosion sample and an assignment to a bootstrap block
    # are different things. Do not invent matches for the unlinked records.
    lonlat=['lon','lat']
    p=paths[lonlat].to_numpy()
    s=soil[lonlat].to_numpy()
    distance,ix=cKDTree(s).query(p,p=np.inf,k=2)
    tol=5.5e-5+1e-12
    if (distance[:,1]<=tol).any(): raise ValueError("Ambiguous spatial link")
    a=soil[['area_ha','slope_percent','soil_loss_downslope_t_ha_yr']].to_numpy()[ix[:,0]]
    b=paths[['ha','slope_percent','soil_loss_downslope_rows_t_per_ha']].to_numpy()
    ok=(distance[:,0]<=tol)&(np.abs(a-b)<=.005005+1e-10).all(axis=1)
    if np.unique(ix[ok,0]).size!=ok.sum(): raise ValueError("Repeated spatial match")
    t=paths[['field_number','sampling_weight']].copy()
    t['erosion_block']=pd.Series(soil.block.to_numpy()[ix[:,0]],dtype='Int64').where(ok)
    t=t.sort_values('field_number')
    # field_number is the row in the concatenation of ordered block files.
    # Every block has one path sampling weight, which can recur across blocks.
    # Propagate only within an uninterrupted run of equal weights. An unknown
    # bracketed by two different labels would remain ambiguous and fail here.
    runs=t.sampling_weight.ne(t.sampling_weight.shift()).cumsum()
    g=t.groupby(runs).erosion_block
    forward=g.ffill()
    backward=g.bfill()
    if not forward.fillna(backward).equals(backward.fillna(forward)):
        raise ValueError("Conflicting block anchors in a run of equal weights")
    t['bootstrap_block']=forward.fillna(backward)
    t['assignment']=np.where(t.erosion_block.notna(),'matched','inferred')
    if (t.bootstrap_block.isna().any() or not t.bootstrap_block.is_monotonic_increasing
        or t.bootstrap_block.nunique()!=240 or t.groupby('bootstrap_block').size().max()>15):
        raise ValueError("Block reconstruction did not meet the design checks")
    return t.sort_index().drop(columns='sampling_weight')


def angle(x,y):
    return np.abs((x-y+90)%180-90)


def terms(name,d):
    # Each record contributes a numerator and a denominator to each metric.
    metrics={}
    if name=='US':
        x=d.fall_line_azimuth%90
        a=np.minimum(x,90-x)
        m=d.worked_on_contour.notna()
        for lab,s in [('survey','rectangular survey'),('irregular','irregular division')]:
            for i,(lo,hi) in enumerate([(0,15),(15,30),(30,46)]):
                k=d.land_division.eq(s)&(a>=lo)&(a<hi)&m
                metrics[lab+'_'+str(i)]=(k*d.worked_on_contour.fillna(0),k)
        metrics['classifiable']=(m,np.ones(len(d)))
    elif name=='paths':
        area=d.sampling_weight*d.ha
        w=area*d.soil_loss_downslope_rows_t_per_ha
        for j in ['one_contour','each_strip','exact_contour','exact_contour_with_strips']:
            metrics['reduction_'+j]=(w*(d.relative_loss_present_rows-d['relative_loss_'+j]),w*d.relative_loss_present_rows)
        for j in ['one_contour','each_strip']:
            metrics['time_'+j]=(area*(d['relative_time_'+j]-d.relative_time_present_rows),area*d.relative_time_present_rows)
        metrics['grass_fraction']=(area*d.share_of_strips,area)
    elif name=='soil':
        area=d.sampling_weight*d.area_ha
        w=area*d.soil_loss_downslope_t_ha_yr
        # Orientation descriptors are sample checks, not census estimates.
        # The released elongation values are rounded to two decimals.
        e=area*(d.elongation>=1.5)
        theta=90-angle(d.long_axis_azimuth,d.fall_line_azimuth)
        metrics['sample_A']=(e*np.cos(np.radians(2*theta)),e)
        metrics['sample_lt30']=(e*(theta<30),e)
        for c in ['P_present','P_contour','P_present_long_slopes','P_contour_long_slopes']:
            metrics[c]=(w*d[c],w)
        metrics['overestimate']=(w*(1-d.P_present),w*d.P_present)
        metrics['overestimate_long_slopes']=(w*(1-d.P_present_long_slopes),w*d.P_present_long_slopes)
        metrics['underestimate']=(w*(d.P_present-d.P_contour),w*d.P_present)
        metrics['protection']=(w*(1-d.P_present),w*(1-d.P_contour))
        metrics['best_straight_protection']=(w*(1-d.P_best_straight),w*(1-d.P_contour))
    elif name=='roads':
        near=d.distance_to_road_m<500
        for c,az in [('road',d.road_azimuth),('contour',d.fall_line_azimuth)]:
            t=angle(d.long_axis_azimuth,az)
            metrics[c+'_within500']=(near&(np.minimum(t,90-t)<15),near)
        adj=d.distance_to_road_m<30
        rho=angle(d.road_azimuth,d.fall_line_azimuth)
        q=np.minimum(rho,90-rho)
        contour=(90-angle(d.long_axis_azimuth,d.fall_line_azimuth))<15
        for label,sel in [('low',q<15),('high',q>=30)]:
            metrics['contour_adjacent_'+label]=(adj&sel&contour,adj&sel)
    return metrics


def summarize(name,d,screen,cls=None):
    metrics=terms(name,d)
    blk=pd.factorize(d.block if cls is None else cls.bootstrap_block)[0]
    B=blk.max()+1
    reps=2000 if name=='US' else 1000
    seed={'roads':2026,'soil':1,'US':5,'paths':5}[name]
    M=np.random.default_rng(seed).multinomial(B,np.ones(B)/B,size=reps).astype(float)
    masks={'released':np.ones(len(d),bool),
           'overview40':screen.overview.eq(40).to_numpy(),
           'native40':screen.native.eq(40).to_numpy(),
           'both40':(screen.overview.eq(40)&screen.native.eq(40)).to_numpy(),
           'stable_both40':(screen.overview_stable40.eq(1)&screen.native_stable40.eq(1)).to_numpy()}
    if cls is not None: masks['matched_blocks_only']=cls.assignment.eq("matched").to_numpy()
    out=[]
    coverage=[]
    area=d.sampling_weight*d.ha if name=='paths' else (d.area_ha*d.sampling_weight if name=='soil' else d.area_ha)
    weights=area*(d.soil_loss_downslope_rows_t_per_ha if name=='paths' else d.soil_loss_downslope_t_ha_yr) if name in ('paths','soil') else None
    for label,k in masks.items():
        coverage.append(dict(sample=name,screen=label,n=len(d),retained=k.sum(),fraction=k.mean(),
                             area_fraction=area[k].sum()/area.sum(),
                             potential_loss_fraction=weights[k].sum()/weights.sum() if weights is not None else np.nan))
        def aggregate(v):
            return np.bincount(blk[k],weights=np.asarray(v,dtype=float)[k],minlength=B)
        totals=np.stack([aggregate(v) for pair in metrics.values() for v in pair],axis=1)
        boot=np.vstack((totals.sum(axis=0),M@totals))
        with np.errstate(invalid='ignore',divide='ignore'):
            value=boot[:,::2]/boot[:,1::2]
        z={key:value[:,i] for i,key in enumerate(metrics)}
        n={key:np.count_nonzero(np.asarray(v,dtype=float)[k]) for key,(u,v) in metrics.items()}
        if name=='US':
            z['contrast_difference']=z['survey_0']-z['survey_2']-z['irregular_0']+z['irregular_2']
            n['contrast_difference']=sum(n[q] for q in ('survey_0','survey_2','irregular_0','irregular_2'))
        if name=='paths':
            z['time_per_cropped_ha']=(1+z['time_each_strip'])/(1-z['grass_fraction'])-1
            n['time_per_cropped_ha']=k.sum()
        if label=='released': base=z
        for key,a in z.items():
            delta=a-base[key]
            lo,hi=np.nanpercentile(a[1:],[2.5,97.5])
            dlo,dhi=np.nanpercentile(delta[1:],[2.5,97.5])
            out.append(dict(sample=name,screen=label,metric=key,n=n[key],estimate=a[0],
                            lower=lo,upper=hi,change=delta[0],change_lower=dlo,change_upper=dhi,
                            bootstrap_draws=reps,valid_draws=np.isfinite(a[1:]).sum()))
    return pd.DataFrame(out),pd.DataFrame(coverage)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    out=args.out or args.data/'worldcover'
    check=pd.read_csv(out/'coordinate_checksums.csv').set_index("source")
    S=source(args.data,"soil")
    T=source(args.data,"paths")
    cls=blocks(S,T)
    cls.to_csv(out/'path_blocks.csv',index=False)
    reports=[];coverage=[];pairs=[]
    for name in TABLES:
        d=S if name=='soil' else T if name=='paths' else source(args.data,name)
        crc=hashlib.sha256(d[['lon','lat']].to_numpy(dtype='<f8',copy=True).tobytes()).hexdigest()
        if crc!=check.loc[name,'coordinate_sha256']:raise ValueError('Coordinates differ: '+name)
        sc=pd.read_csv(out/f'{name}_mask.csv.gz',dtype="uint8")
        if len(sc)!=len(d):raise ValueError("Mismatched mask table length")
        pairs.append(sc.groupby(['overview','native']).size().rename("records").reset_index().assign(sample=name))
        a,b=summarize(name,d,sc,cls if name=='paths' else None)
        reports.append(a);coverage.append(b)
    summary=pd.concat(reports,ignore_index=True)
    summary.to_csv(out/'mask_estimates.csv',index=False,float_format='%.9f')
    pd.concat(coverage,ignore_index=True).to_csv(out/'mask_coverage.csv',index=False,float_format='%.9f')
    pd.concat(pairs,ignore_index=True).to_csv(out/'class_pairs.csv',index=False)
    print(summary.loc[summary.metric.isin(['contrast_difference','reduction_each_strip','overestimate',
          'sample_A','sample_lt30','road_within500']),['sample','screen','metric','n','estimate','lower','upper','change']].round(6).to_string(index=False))
if __name__=='__main__':main()

