
from homelib import *
from fieldgeom import geom, from_wkb, direction
import numba as nb, functools, pickle
DT=np.dtype([('lon','f4'),('lat','f4'),('area','f4'),('az','u2'),('dir','u2'),('el','u2'),('score','u1'),('s45','u2'),('d45','u2'),('s90','u2'),('d90','u2'),('z','i2'),('lr','u2'),('lc','u2'),('ld','u2')])
@nb.njit(cache=True,fastmath=True)
def spans(xy,ring,ang,n):
    """extent (m) of each polygon perpendicular to three azimuths"""
    out=np.zeros((n,3))
    for p in range(n):
        a,b=ring[p],ring[p+1]
        if b-a<4: continue
        lon0,lat0=xy[a,0],xy[a,1]; kx=111320.0*np.cos(lat0*np.pi/180); ky=110574.0
        for j in range(3):
            t=ang[p,j]*np.pi/180; c=np.cos(t); s=np.sin(t); lo=1e18; hi=-1e18
            for i in range(a,b):
                q=(xy[i,0]-lon0)*kx*c-(xy[i,1]-lat0)*ky*s        # coordinate across the azimuth
                if q<lo: lo=q
                if q>hi: hi=q
            out[p,j]=hi-lo
    return out

import threading, collections; cv2.setNumThreads(1)
_LK=threading.Lock(); _KL={}; _CC=collections.OrderedDict(); NMAX=5
def grads(la,lo):
    k=(la,lo)
    with _LK:
        if k in _CC: _CC.move_to_end(k); return _CC[k]
        l=_KL.setdefault(k,threading.Lock())
    with l:
        with _LK:
            if k in _CC: return _CC[k]
        r=_grads(la,lo)
        with _LK:
            _CC[k]=r
            while len(_CC)>NMAX: _CC.popitem(last=False)
        return r
def _grads(la,lo):
    t=f"Copernicus_DSM_COG_10_{'N' if la>=0 else 'S'}{abs(la):02d}_00_{'E' if lo>=0 else 'W'}{abs(lo):03d}_00_DEM"; r=None; u=f"https://copernicus-dem-30m.s3.amazonaws.com/{t}/{t}.tif"
    for a in range(6):
        try: buf=urllib.request.urlopen(u,timeout=120).read(); break
        except urllib.error.HTTPError as ex:
            if ex.code in (403,404): return None
            time.sleep(1+a)
        except Exception: time.sleep(1+a)
    else: return None
    with rasterio.MemoryFile(buf) as mf:
        with mf.open() as d: z,T=d.read(1).astype('f4'),d.transform
    del buf; dy=-T.e*110574; lat=T.f+(np.arange(z.shape[0])+.5)*T.e; dx=T.a*111320*np.cos(np.radians(lat)); G=[]
    for sg in ((45.,90.) if (la*7+lo*13)%10==0 else (45.,)): G.append(cv2.GaussianBlur(z,(0,0),sigmaX=float(sg/dx.mean()),sigmaY=float(sg/dy),borderType=cv2.BORDER_REPLICATE))
    return z.shape,T,(dx.astype('f4'),float(dy),G)
def slopes(lon,lat):
    n=len(lon); o=np.full((n,5),np.nan,'f4'); la=np.floor(lat).astype(int); lo=np.floor(lon).astype(int)
    for key in sorted(set(zip(la.tolist(),lo.tolist()))):
        m=np.flatnonzero((la==key[0])&(lo==key[1])); r=grads(*key)
        if r is None: continue
        (H,W),T,(dx,dy,G)=r; rr=np.clip((lat[m]-T.f)/T.e-.5,1,H-2.001); cc=np.clip((lon[m]-T.c)/T.a-.5,1,W-2.001); i=rr.astype(int); j=cc.astype(int); fr=(rr-i).astype('f4'); fc=(cc-j).astype('f4'); w=((1-fr)*(1-fc),fr*(1-fc),(1-fr)*fc,fr*fc)
        for k,zs in enumerate(G):
            a=0.; b=0.
            for (di,dj),ww in zip(((0,0),(1,0),(0,1),(1,1)),w):
                p,q=i+di,j+dj; a=a+ww*(zs[p,np.minimum(q+1,W-1)]-zs[p,q-1])/(2*dx[p]); b=b-ww*(zs[np.minimum(p+1,H-1),q]-zs[p-1,q])/(2*dy)
            o[m,2*k]=np.hypot(a,b)*100; o[m,2*k+1]=np.degrees(np.arctan2(-a,-b))%360
        o[m,4]=G[0][i,j]
    return o
def rowgroup(z,g,year=2025,amin=2000.):
    R,m,S=footer(z,year); t=pq.ParquetFile(HF(R.href,int(R.size_bytes)),metadata=m).read_row_group(int(g),columns=['geometry','metrics:area','score']); ar=t.column('metrics:area').to_numpy(); k=ar>=amin
    if not k.any(): return np.zeros(0,DT)
    xy,rr=from_wkb(t.column('geometry').to_pandas().values[k]); n=len(rr)-1; o=geom(xy,rr,0,n); ok=np.isfinite(o[:,0]); sc=t.column('score').to_numpy()[k]; d=np.where(ok,direction(o),0); s=np.full((n,5),np.nan,'f4'); s[ok]=slopes(o[ok,1],o[ok,2]); dn=np.where(np.isfinite(s[:,1]),s[:,1],0)
    w=np.maximum(spans(xy,rr,np.column_stack([np.where(ok,o[:,3],0),(dn+90)%360,dn]),n),1.); A=o[:,0]; q=lambda v,f=1.,hi=65535:np.clip(np.nan_to_num(np.round(v*f),nan=hi),0,hi)
    E=np.zeros(n,DT); E['lon'],E['lat'],E['area']=o[:,1],o[:,2],A; E['az']=q(o[:,3],100); E['dir']=q(d,100); E['el']=q(o[:,4],100); E['score']=np.clip(sc,0,255); E['s45']=q(s[:,0],100); E['d45']=q(s[:,1],100); E['s90']=q(s[:,2],100); E['d90']=q(s[:,3],100); E['z']=np.clip(np.nan_to_num(s[:,4],nan=-999),-999,32000); E['lr']=q(A/w[:,0]); E['lc']=q(A/w[:,1]); E['ld']=q(A/w[:,2]); return E[ok]
