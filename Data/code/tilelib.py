
import sys, os, io, time, numpy as np, pandas as pd, rasterio, cv2, warnings, concurrent.futures as cf, shapely, urllib.request, pyarrow.parquet as pq
from rasterio.warp import transform as wt, transform_bounds
from scipy import ndimage as ndi
sys.path.insert(0,"."); sys.path.insert(0,".")
import pathlib; CACHE = pathlib.Path('.'); ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', GDAL_HTTP_MAX_RETRY='6', GDAL_HTTP_RETRY_DELAY='1', GDAL_CACHEMAX=256, GDAL_HTTP_MERGE_CONSECUTIVE_RANGES='YES', VSI_CACHE='FALSE', GDAL_NUM_THREADS='1', GDAL_HTTP_TIMEOUT='60')
from fieldgeom import geom, from_wkb, direction
from rasterio.windows import Window
ENV['GDAL_HTTP_USERAGENT']='Mozilla/5.0'
MB="https://data.source.coop/tge-labs/sentinel-2-quarterly-cloudless-mosaics/"; UA={'User-Agent':'Mozilla/5.0'}
IV=pd.read_pickle(CACHE/'ftw_index.pkl')
def hget(u,rng=None,tries=7):
    for a in range(tries):
        try:
            h=dict(UA); 
            if rng: h['Range']=f'bytes={rng[0]}-{rng[1]}'
            return urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=300).read()
        except Exception as e: err=e; time.sleep(1.5*(a+1))
    raise err
class HF(io.RawIOBase):
    def __init__(s,u,size): s.u,s.n,s.p=u,size,0
    def seekable(s): return True
    def readable(s): return True
    def seek(s,o,w=0): s.p={0:o,1:s.p+o,2:s.n+o}[w]; return s.p
    def tell(s): return s.p
    def read(s,n=-1):
        n=s.n-s.p if n<0 else min(n,s.n-s.p)
        if n<=0: return b''
        b=hget(s.u,(s.p,s.p+n-1)); s.p+=len(b); return b
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
_F={}
def footer(z,year=2025):
    k=(z,year)
    if k in _F: return _F[k]
    r=IV[(IV.year==year)&(IV.zone==z)].iloc[0]; pf=pq.ParquetFile(HF(r.href,int(r.size_bytes))); m=pf.metadata; n=[m.row_group(0).column(i).path_in_schema for i in range(m.num_columns)]; ix=[n.index(a) for a in ('bbox.xmin','bbox.ymin','bbox.xmax','bbox.ymax')]
    S=np.array([[m.row_group(g).column(ix[0]).statistics.min,m.row_group(g).column(ix[1]).statistics.min,m.row_group(g).column(ix[2]).statistics.max,m.row_group(g).column(ix[3]).statistics.max] for g in range(m.num_row_groups)]); _F[k]=(r,m,S); return _F[k]
def cop(la,lo,win):
    t=f"Copernicus_DSM_COG_10_{'N' if la>=0 else 'S'}{abs(la):02d}_00_{'E' if lo>=0 else 'W'}{abs(lo):03d}_00_DEM"
    for a in range(5):
        try:
            with rasterio.Env(**ENV):
                with rasterio.open(f"/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/{t}/{t}.tif") as d:
                    w,s,e,n=win; T=d.transform; c0=max(int((w-T.c)/T.a)-10,0);c1=min(int((e-T.c)/T.a)+11,d.width);r0=max(int((n-T.f)/T.e)-10,0);r1=min(int((s-T.f)/T.e)+11,d.height)
                    W=Window(c0,r0,c1-c0,r1-r0); return d.read(1,window=W).astype('f4'),d.window_transform(W)
        except rasterio.errors.RasterioIOError as ex:
            if '404' in str(ex) or 'not exist' in str(ex): return None
            time.sleep(1+a)
    return None
def terrain(lon,lat,sigs=(45.,)):
    """slope %, downslope azimuth at each smoothing scale; elevation; relative height within 300 m"""
    n=len(lon); out=np.full((n,2*len(sigs)+2),np.nan); la=np.floor(lat).astype(int);lo=np.floor(lon).astype(int)
    for key in sorted(set(zip(la.tolist(),lo.tolist()))):
        m=np.flatnonzero((la==key[0])&(lo==key[1])); r=cop(*key,(lon[m].min(),lat[m].min(),lon[m].max(),lat[m].max()))
        if r is None or min(r[0].shape)<12: continue
        z,T=r; dy=-T.e*110574; dx=T.a*111320*np.cos(np.radians(lat[m].mean())); rr=(lat[m]-T.f)/T.e-.5; cc=(lon[m]-T.c)/T.a-.5
        for k,sg in enumerate(sigs):
            zs=cv2.GaussianBlur(z,(0,0),sigmaX=sg/dx,sigmaY=sg/dy,borderType=cv2.BORDER_REPLICATE); gx=np.zeros_like(zs);gy=np.zeros_like(zs); gx[:,1:-1]=(zs[:,2:]-zs[:,:-2])/(2*dx); gy[1:-1]=-(zs[2:]-zs[:-2])/(2*dy)
            a=ndi.map_coordinates(gx,[rr,cc],order=1,mode='nearest'); b=ndi.map_coordinates(gy,[rr,cc],order=1,mode='nearest'); out[m,2*k]=np.hypot(a,b)*100; out[m,2*k+1]=np.degrees(np.arctan2(-a,-b))%360
        zz=cv2.GaussianBlur(z,(0,0),sigmaX=30/dx,sigmaY=30/dy); tp=zz-cv2.GaussianBlur(z,(0,0),sigmaX=250/dx,sigmaY=250/dy); out[m,-2]=ndi.map_coordinates(zz,[rr,cc],order=1,mode='nearest'); out[m,-1]=ndi.map_coordinates(tp,[rr,cc],order=1,mode='nearest')
    return out
def mos(tile,y,q,b,ovr=0):
    for a in range(5):
        try:
            with rasterio.Env(**ENV):
                with rasterio.open(f"/vsicurl/{MB}{y}/Q{q}/{tile}/{b}.tif",overview_level=ovr) as d: return d.read(1),d.transform,d.crs
        except rasterio.errors.RasterioIOError as ex:
            if '404' in str(ex) or 'not exist' in str(ex).lower(): return None
            time.sleep(1+a)
    return None
def tile_polys(tile,year=2025,amin=5000.):
    z=int(tile[:2]); r=None
    for y,q in ((2024,3),(2023,3),(2022,3),(2024,2)):
        r=mos(tile,y,q,'B04',4)
        if r: break
    a,T,crs=r; w,n=T.c,T.f; e=w+100080; s=n-100080; bb=transform_bounds(crs,'EPSG:4326',w,s,e,n)
    R,m,S=footer(z,year); g=np.flatnonzero((S[:,0]<bb[2])&(S[:,2]>bb[0])&(S[:,1]<bb[3])&(S[:,3]>bb[1]))
    def one(i):
        t=pq.ParquetFile(HF(R.href,int(R.size_bytes)),metadata=m).read_row_group(int(i),columns=['id','geometry','metrics:area','score']); ids=t.column('id').to_pandas(); k=ids.str.startswith(tile+'-').values&(t.column('metrics:area').to_numpy()>=amin); return t.column('geometry').to_pandas().values[k],t.column('score').to_numpy()[k]
    with cf.ThreadPoolExecutor(6) as ex: L=list(ex.map(one,g))
    return np.concatenate([a for a,_ in L]),np.concatenate([b for _,b in L]),(w,n,crs)
def label(wkb,w,n,crs,res=20,size=5004):
    gm=shapely.get_exterior_ring(shapely.from_wkb(wkb)); ok=~shapely.is_missing(gm); lab=np.zeros((size,size),'i4'); xy=shapely.get_coordinates(gm[ok]); X,Y=wt('EPSG:4326',crs,xy[:,0],xy[:,1]); c=np.column_stack([(np.asarray(X)-w)/res-.5,(n-np.asarray(Y))/res-.5]); k=np.zeros(ok.sum()+1,int); np.cumsum(shapely.get_num_coordinates(gm[ok]),out=k[1:]); pts=np.round(c*16).astype('i4'); idx=np.flatnonzero(ok)
    for j,i in enumerate(idx): cv2.fillPoly(lab,[pts[k[j]:k[j+1]]],int(i)+1,lineType=cv2.LINE_8,shift=4)
    ed=np.zeros_like(lab,bool); ed[1:]|=lab[1:]!=lab[:-1]; ed[:-1]|=lab[1:]!=lab[:-1]; ed[:,1:]|=lab[:,1:]!=lab[:,:-1]; ed[:,:-1]|=lab[:,1:]!=lab[:,:-1]; lab[ed]=0; return lab
def tile_table(tile,years=(2019,2022,2024),amin=5000.,year=2025):
    wkb,score,(w,n,crs)=tile_polys(tile,year,amin)
    if len(wkb)<200: return None
    xy,rr=from_wkb(wkb); o=geom(xy,rr,0,len(rr)-1); t=terrain(o[:,1],o[:,2],(45.,90.)); lab=label(wkb,w,n,crs); fl=np.flatnonzero(lab.ravel()); li=lab.ravel()[fl]-1; N=len(wkb); npx=np.bincount(li,minlength=N)
    d=pd.DataFrame(np.column_stack([o,direction(o),t]),columns=['area','lon','lat','az','elong','ed','es','per','dir','slope','down','slope90','down90','elev','tpi']); d['score']=score; d['npx']=npx; d['tile']=tile
    jobs=[(y,q,b) for y in years for q in (1,2,3,4) for b in ('B02','B03','B04','B08')]
    def job(a):
        r=mos(tile,*a[:2],a[2],0)
        if r is None or r[0].shape!=(5004,5004): return None
        v=r[0].ravel()[fl].astype('f4'); g=v>-3000; return np.bincount(li,np.where(g,v,0),minlength=N)/np.maximum(np.bincount(li,g,minlength=N),1),np.bincount(li,g,minlength=N)
    with cf.ThreadPoolExecutor(5) as ex: R=list(ex.map(job,jobs))
    for a,r in zip(jobs,R):
        if r is None: continue
        d[f'{a[2]}_{a[0]}_{a[1]}']=np.where(r[1]>=np.maximum(0.7*npx,6),r[0],np.nan).astype('f4')
    return d
