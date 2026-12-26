"""Recompute both sides of the WorldCover filter for 12 purposively selected 0.25-degree cells.
Run from Data/code after setting up the environment. Internet required. No global inference.
Each cell is the one with most mapped slope fields near a reference point, away from UTM seams.
"""
import numpy as np, pandas as pd, concurrent.futures as cf, urllib.request as ur, time, io, math, sys
from pathlib import Path
import rasterio
from rasterio.windows import Window
import pyarrow.parquet as pq
cache=Path("cell_cache")
cache.mkdir(exist_ok=True)
if not Path('ftw_index.pkl').exists():
    b=ur.urlopen('https://data.source.coop/ftw/global-data-2e/index/vector.parquet',timeout=120).read()
    pd.read_parquet(io.BytesIO(b)).to_pickle('ftw_index.pkl')
from censuslib import geom,from_wkb,slopes,footer,HF
import censuslib
censuslib.NMAX=2
# Longitude, latitude. Two windows per inhabited continent.
centers=[(-94,41),(-82,40),(-51,-24),(-63,-33),(16,49),(-4,38),(38,10),(30,-29),(35,38),(112,34),(148,-35),(175,-38)]
grid=pd.read_csv('../orientation_and_P_factor_0p25deg.csv')
def select(a,b):
    d=grid[(abs(grid.lon-a)<2)&(abs(grid.lat-b)<2)&((grid.lon%6)>.5)&((grid.lon%6)<5.5)]
    r=d.loc[d.hillslope_fields.idxmax()]
    return int((r.lon+180)//6)+1,r.lon-.125,r.lat-.125,int(r.hillslope_fields)
cells=[select(*a) for a in centers]
def groups(t):
    zone,x,y,old=t
    R,m,S=footer(zone,2025)
    ids=np.flatnonzero((S[:,0]<x+.25005)&(S[:,1]<y+.25005)&(S[:,2]>=x-.00005)&(S[:,3]>=y-.00005))
    print(zone,x,y,'groups',len(ids),'of',len(S),'rows',sum(m.row_group(j).num_rows for j in ids),flush=True)
    return [(zone,int(j),x,y) for j in ids]
def read_group(t):
    zone,j,x,y=t
    path=cache/f'cell_{zone}_{j}_{x}_{y}.npy'
    if path.exists():return
    R,m,_=footer(zone,2025)
    r=pq.ParquetFile(HF(R.href,int(R.size_bytes)),metadata=m).read_row_group(j,columns=['geometry','metrics:area'])
    k=r.column('metrics:area').to_numpy()>=2000
    if k.any():
        xy,rr=from_wkb(r.column('geometry').to_numpy()[k])
        o=geom(xy,rr,0,len(rr)-1)
        # Match the half-open bins and float32 precision of p_factor_all_fields.py.
        gx=((o[:,1].astype('f4')+180)/.25).astype(int)
        gy=((90-o[:,2].astype('f4'))/.25).astype(int)
        o=o[np.isfinite(o[:,0])&(gx==int((x+180)*4))&(gy==int((90-y-.25)*4)),:5]
    else:o=np.zeros((0,5))
    np.save(path,o)
def dem(t):
    zone,x,y,old=t
    la,lo=math.floor(y),math.floor(x)
    name=f"Copernicus_DSM_COG_10_{'N' if la>=0 else 'S'}{abs(la):02d}_00_{'E' if lo>=0 else 'W'}{abs(lo):03d}_00_DEM"
    f=cache/(name+'.tif')
    if not f.exists():
        b=ur.urlopen(f'https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif',timeout=150).read()
        with rasterio.MemoryFile(b) as mf:
            with mf.open() as d:assert d.height>3000
        f.write_bytes(b)
    return f
def cover(t,lon,lat):
    from worldcover_check import one
    _,x,y,_=t
    xy=np.column_stack([lon.astype('f4').astype(float),lat.astype('f4').astype(float),np.zeros(len(lon))])
    if len(xy)==0: raise ValueError(t)
    keys=xy[:,:2]//3*3
    vals=np.zeros((len(lon),4),'u1')
    for key in np.unique(keys,axis=0):
        ids=np.flatnonzero((keys==key).all(axis=1))
        vals[ids]=one(tuple(key),ids,xy,cache)[2]
    return vals[:,0],vals[:,2]
def process(t,ids,demfile):
    zone,x,y,old=t
    o=np.vstack([np.load(cache/f'cell_{z}_{j}_{x}_{y}.npy') for z,j,_,_ in ids])
    # Evaluate the study's original slope routine, using only the cached DEM of this cell.
    import types
    client=censuslib.urllib
    def localdem(url,**kw):
        if isinstance(url,str) and url.endswith('/'+demfile.name):return io.BytesIO(demfile.read_bytes())
        return ur.urlopen(url,**kw)
    censuslib.urllib=types.SimpleNamespace(request=types.SimpleNamespace(urlopen=localdem),error=client.error)
    try:s=slopes(o[:,1],o[:,2])
    finally:censuslib.urllib=client
    assert np.isfinite(s[:,:2]).all()
    ss=np.round(s[:,0]*100)/100
    h=(ss>=3)&(ss<40)
    o=o[h];s=s[h]
    th=abs((np.round(o[:,3]*100)/100-np.round(s[:,1]*100)/100)%180-90)
    el=np.round(o[:,4]*100)>=150
    a=o[:,0].astype('f4').astype(float)/1e4
    v,b=cover(t,o[:,1],o[:,2])
    ans=dict(lon=x+.125,lat=y+.125,utm_zone=zone,groups=len(ids),candidates=len(o),archived_n=old,unknown_coarse=int((v==0).sum()),unknown_native=int((b==0).sum()),lost=int(((v==40)&(b!=40)).sum()),gained=int(((v!=40)&(b==40)).sum()))
    for key,k in [('overview_or_zero',(v==40)|(v==0)),('overview',v==40),('native',b==40)]:
        e=k&el
        ans.update({key+'_n':int(k.sum()),key+'_ha':a[k].sum(),key+'_axis_n':int(e.sum()),key+'_axis_ha':a[e].sum(),key+'_A':np.average(np.cos(np.radians(th[e]*2)),weights=a[e]),key+'_within30':np.average(th[e]<30,weights=a[e])})
    print('checked',x,y,old,ans['overview_n'],ans['native_n'],flush=True)
    return ans
if __name__=='__main__':
    with cf.ThreadPoolExecutor(8) as ex:
        G=list(ex.map(groups,cells))
        if '--plan' in sys.argv:sys.exit(0)
        assert all(G)
        with cf.ThreadPoolExecutor(3) as images:
            demf=[images.submit(dem,c) for c in cells]

            jobs=[[ex.submit(read_group,k) for k in q] for q in G]
            results=[]
            for c,r,q,d in zip(cells,G,jobs,demf):
                for f in q:f.result()

                results.append(process(c,r,d.result()))
                pd.DataFrame(results).to_csv(cache/'partial.csv',index=False)
    dest=Path('../sensitivity')
    dest.mkdir(exist_ok=True)
    pd.DataFrame(results).to_csv(dest/'paired_cells.csv',index=False,float_format='%.9f')





