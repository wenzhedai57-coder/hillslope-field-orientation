# Independent check of the passes: vector geometry (buffers of contour lines) instead of the distance raster of job_path2.py
import sys; sys.path.insert(0,'.'); import numpy as np, pandas as pd, shapely, contourpy, math, pickle, warnings; from shapely.geometry import LineString, MultiLineString, Polygon; from shapely.ops import linemerge, unary_union; warnings.filterwarnings('ignore')
import job_path2 as J; from censuslib import grads; from turnlib import sfac, mexp, PX, PY, LX, LY
from scipy.ndimage import map_coordinates
U=pd.read_pickle('./rowdir/us_rows.pkl'); U=U[(U.s>=3)&(U.s<16)].sample(60,random_state=11); O=[]
def parts(g): return [p for p in shapely.get_parts(g) if p.geom_type=='LineString' and p.length>0] if g is not None and not g.is_empty else []
def merged(g):
    L=parts(g)
    if not L: return []
    m=linemerge(MultiLineString([list(l.coords) for l in L])); return parts(m) if m.geom_type!='LineString' else [m]
for r in U.itertuples():
    ring=shapely.get_coordinates(shapely.get_exterior_ring(shapely.from_wkb(r.ll) if isinstance(r.ll,bytes) else r.ll)); lon0,lat0=float(r.lon),float(r.lat); area=float(r.area)
    try: a=J.field(ring,lon0,lat0,area,1.)
    except Exception as e: print('err',repr(e)[:80]); continue
    if not a or a['one'] is None or a['strips'] is None: continue
    kx,ky=111320.*math.cos(math.radians(lat0)),110574.; X,Y=(ring[:,0]-lon0)*kx,(ring[:,1]-lat0)*ky; P=Polygon(np.column_stack([X,Y])); P=P if P.is_valid else P.buffer(0); (Hh,Ww),T,(dx,dy,G)=grads(int(math.floor(lat0)),int(math.floor(lon0))); zs=G[0]; g=8.; gx=np.arange(X.min()-120,X.max()+128,g); gy=np.arange(Y.min()-120,Y.max()+128,g); LO,LA=np.meshgrid(lon0+gx/kx,lat0+gy/ky); mr,mc=(LA-T.f)/T.e-.5,(LO-T.c)/T.a-.5; r0,c0=int(max(mr.min()-6,0)),int(max(mc.min()-6,0)); zz=zs[r0:int(mr.max())+8,c0:int(mc.max())+8].astype(float); Z=map_coordinates(zz,[mr-r0,mc-c0],order=3,mode='nearest'); gY,gX=np.gradient(Z,g)
    at=lambda A,x,y: map_coordinates(A,[(y-gy[0])/g,(x-gx[0])/g],order=1,mode='nearest'); cg=contourpy.contour_generator(gx,gy,Z,fill_type='OuterOffset'); w=a['w']
    sx,sy=np.meshgrid(np.arange(X.min(),X.max(),4),np.arange(Y.min(),Y.max(),4)); k=shapely.contains_xy(P,sx.ravel(),sy.ravel()); sx,sy=sx.ravel()[k],sy.ravel()[k]; zi=at(Z,sx,sy); si=np.hypot(at(gX,sx,sy),at(gY,sx,sy))*100; lam=a['one'].get('lam',None)
    def fill(lo,hi):
        pol,off=cg.filled(lo,hi); Q=[]
        for p,o in zip(pol,off): Q.append(Polygon(p[o[0]:o[1]],[p[o[i]:o[i+1]] for i in range(1,len(o)-1)]).buffer(0))
        return unary_union(Q)
    def guide(lev): return unary_union([LineString(l) for l in cg.lines(lev) if len(l)>1 and LineString(l).intersects(P)])
    def measure(lines):
        L=N=0; num=den=th=n=0.
        for l in lines:
            if l.length<w: continue
            N+=1; L+=l.length; d=np.arange(0,l.length,2.); p=shapely.get_coordinates(shapely.line_interpolate_point(l,d)); q0=shapely.get_coordinates(shapely.line_interpolate_point(l,np.maximum(d-3,0))); q1=shapely.get_coordinates(shapely.line_interpolate_point(l,np.minimum(d+3,l.length))); v=q1-q0; az=np.arctan2(v[:,1],v[:,0]); A,B=at(gX,p[:,0],p[:,1]),at(gY,p[:,0],p[:,1]); s=np.hypot(A,B)*100; con=np.arctan2(B,A)+np.pi/2; f=np.abs(np.sin(az-con)); Po=np.interp(s,PX,PY); W=sfac(s)*(LAM/22.13)**mexp(s); num+=(W*(Po+(1-Po)*np.sqrt(f))).sum(); den+=W.sum(); th+=np.degrees(np.arcsin(np.clip(f,0,1))).sum(); n+=len(d)
        return dict(L=L,N=N,P0=num/max(den,1e-9),th=th/max(n,1))
    ms=float(si.mean()); A_,B_g=at(gX,sx,sy).mean(),at(gY,sx,sy).mean(); mdn=math.atan2(-B_g,-A_); u=X*math.cos(mdn+np.pi/2)+Y*math.sin(mdn+np.pi/2); LAM=min(max(area/max(u.max()-u.min(),1.),5.),122.)
    # one contour line through the middle
    gl=guide(float(np.median(zi))); D=shapely.hausdorff_distance(P,gl) if not gl.is_empty else 0; lines=merged(gl.intersection(P))
    for q in range(1,int(P.hausdorff_distance(gl)/w)+3): lines+=merged(gl.buffer(q*w,quad_segs=16).boundary.intersection(P))
    one=measure(lines)
    # below every strip
    lcm=float(np.interp(ms,LX,LY)); dz=lcm*ms/100; zt,zb=np.percentile(zi,99),np.percentile(zi,1); lev=[zt-dz*q for q in range(1,400) if zt-dz*q>zb+.15*dz]; st=None
    if lev:
        lines=[]; gra=0.; big=1e6
        for e,lv in enumerate(lev):
            gd=guide(lv)
            if gd.is_empty: lines=None; break
            lowr=fill(lev[e+1] if e+1<len(lev) else -big,lv).intersection(P); strip=gd.buffer(4.5,quad_segs=8).intersection(lowr); gra+=strip.area; mx=int((lowr.hausdorff_distance(gd) if not lowr.is_empty else 0)/w)+3
            for q in range(mx): lines+=merged(gd.buffer(4.5+(q+.5)*w,quad_segs=16).boundary.intersection(lowr))
            if e==0:
                top=fill(lv,big).intersection(P); mx=int((top.hausdorff_distance(gd) if not top.is_empty else 0)/w)+3
                for q in range(mx): lines+=merged(gd.buffer((q+.5)*w,quad_segs=16).boundary.intersection(top))
        if lines is not None: st=measure(lines); st['grass']=gra/P.area
    O.append(dict(ha=area/1e4,s=ms,w=w,**{f'one_{k}_r':a['one'][k] for k in ('L','N','P0','th')},**{f'one_{k}_v':v for k,v in one.items()},**({f'st_{k}_r':a['strips'][k] for k in ('L','N','P0','th','grass')} if st else {}),**({f'st_{k}_v':v for k,v in st.items()} if st else {})))
D=pd.DataFrame(O); D.to_pickle('./check_paths.pkl'); print(len(D),'fields, with strips',D.st_L_v.notna().sum())
for m in ('one','st'):
    q=D[D[f'{m}_L_v'].notna()]
    for k in ('L','N','P0','th')+(('grass',) if m=='st' else ()): x,y=q[f'{m}_{k}_r'],q[f'{m}_{k}_v']; print(m,k,'raster %.3f vector %.3f ratio of sums %.3f  correlation %.3f'%(x.mean(),y.mean(),x.sum()/y.sum(),np.corrcoef(x,y)[0,1]))
    t=lambda s_: (q[f'{m}_L_{s_}']+40*q[f'{m}_N_{s_}'])*q.w; print(m,'field time, raster over vector %.3f'%(t('r').sum()/t('v').sum()))
