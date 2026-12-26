
from censuslib import *
import threading, collections
WCD=collections.OrderedDict(); WL=threading.Lock(); WK={}
def wct(la,lo):
    k=(la,lo)
    with WL:
        if k in WCD: WCD.move_to_end(k); return WCD[k]
        l=WK.setdefault(k,threading.Lock())
    with l:
        with WL:
            if k in WCD: return WCD[k]
        t=f"{'N' if la>=0 else 'S'}{abs(la):02d}{'E' if lo>=0 else 'W'}{abs(lo):03d}"; r=None
        for a in range(4):
            try:
                with rasterio.Env(**ENV):
                    with rasterio.open(f"/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif",overview_level=1) as d: r=(d.read(1),d.transform)
                break
            except rasterio.errors.RasterioIOError as ex:
                if '404' in str(ex) or 'not exist' in str(ex): break
                time.sleep(1+a)
        with WL:
            WCD[k]=r
            while len(WCD)>8: WCD.popitem(last=False)
        return r
def wclass(lon,lat):
    o=np.zeros(len(lon),'u1'); la=(np.floor(lat/3)*3).astype(int); lo=(np.floor(lon/3)*3).astype(int)
    for k in sorted(set(zip(la.tolist(),lo.tolist()))):
        m=np.flatnonzero((la==k[0])&(lo==k[1])); r=wct(*k)
        if r is None: continue
        a,T=r; i=np.clip(((lat[m]-T.f)/T.e).astype(int),0,a.shape[0]-1); j=np.clip(((lon[m]-T.c)/T.a).astype(int),0,a.shape[1]-1); o[m]=a[i,j]
    return o
