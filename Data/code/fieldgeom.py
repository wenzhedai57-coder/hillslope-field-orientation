
import numpy as np, numba as nb, shapely
@nb.njit(cache=True,fastmath=True)
def geom(xy,ring,poly,n):
    """xy: flat lon/lat of outer rings; ring offsets per polygon. Returns area(m2), cx, cy, principal-axis angle (deg from north, clockwise, 0-180),
    elongation (sqrt of eigenvalue ratio), dominant edge direction mod 90 (deg from north) and its strength (0-1), perimeter"""
    out=np.full((n,8),np.nan)
    for p in range(n):
        a,b=ring[p],ring[p+1]
        if b-a<4: continue
        lon0,lat0=xy[a,0],xy[a,1]; kx=111320.0*np.cos(lat0*np.pi/180); ky=110574.0
        A=0.0;Sx=0.0;Sy=0.0;Ixx=0.0;Iyy=0.0;Ixy=0.0;C4=0.0;S4=0.0;L=0.0
        for i in range(a,b-1):
            x0=(xy[i,0]-lon0)*kx;y0=(xy[i,1]-lat0)*ky;x1=(xy[i+1,0]-lon0)*kx;y1=(xy[i+1,1]-lat0)*ky
            c=x0*y1-x1*y0; A+=c;Sx+=(x0+x1)*c;Sy+=(y0+y1)*c
            Ixx+=(x0*x0+x0*x1+x1*x1)*c;Iyy+=(y0*y0+y0*y1+y1*y1)*c;Ixy+=(x0*y1+2*x0*y0+2*x1*y1+x1*y0)*c
            dx=x1-x0;dy=y1-y0;l=np.sqrt(dx*dx+dy*dy)
            if l>0:
                t=np.arctan2(dx,dy);C4+=l*np.cos(4*t);S4+=l*np.sin(4*t);L+=l
        A*=0.5
        if abs(A)<1: continue
        cx=Sx/(6*A);cy=Sy/(6*A)
        mxx=Ixx/(12*A)-cx*cx;myy=Iyy/(12*A)-cy*cy;mxy=Ixy/(24*A)-cx*cy
        th=0.5*np.arctan2(2*mxy,mxx-myy)              # math angle of the major axis
        d=np.sqrt((mxx-myy)**2+4*mxy*mxy);l1=(mxx+myy+d)/2;l2=max((mxx+myy-d)/2,1e-6)
        az=(90-th*180/np.pi)%180
        ed=(np.arctan2(S4,C4)/4*180/np.pi)%90
        out[p]=(abs(A),lon0+cx/kx,lat0+cy/ky,az,np.sqrt(l1/l2),ed,np.sqrt(C4*C4+S4*S4)/max(L,1e-9),L)
    return out
def from_wkb(buf):
    g=shapely.from_wkb(buf); e=shapely.get_exterior_ring(g); bad=shapely.is_missing(e)
    if bad.any():      # multipolygons: keep the largest part
        for i in np.flatnonzero(bad):
            q=g[i]; e[i]=max(q.geoms,key=lambda a:a.area).exterior if q is not None and hasattr(q,'geoms') and len(q.geoms) else shapely.LinearRing([(0,0),(0,1e-9),(1e-9,0)])
    n=shapely.get_num_coordinates(e); xy=shapely.get_coordinates(e); r=np.zeros(len(e)+1,'i8'); np.cumsum(n,out=r[1:]); return xy,r
def direction(o,emin=0.0):
    """field direction 0-180 deg: the rectangle side (edge direction) nearest the long axis"""
    az,ed=o[:,3],o[:,5]; k=np.round((az-ed)/90); return (ed+90*k)%180
