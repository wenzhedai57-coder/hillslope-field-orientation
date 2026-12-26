# Straight rows along the long axis counted by the raster of job_path.py and by clipped lines, for the fields of check_paths.py
import sys; sys.path.insert(0,'.'); import numpy as np, pandas as pd, shapely, math, cv2; from shapely.geometry import Polygon, LineString; import job_path as J
U=pd.read_pickle('./rowdir/us_rows.pkl'); U=U[(U.s>=3)&(U.s<16)].sample(60,random_state=11); D=pd.read_pickle('./check_paths.pkl'); O=[]
for r in U.itertuples():
    ring=shapely.get_coordinates(shapely.get_exterior_ring(shapely.from_wkb(r.ll) if isinstance(r.ll,bytes) else r.ll)); lon0,lat0,area=float(r.lon),float(r.lat),float(r.area); kx,ky=111320.*math.cos(math.radians(lat0)),110574.; X,Y=(ring[:,0]-lon0)*kx,(ring[:,1]-lat0)*ky; w=next(b for a,b in J.WC if area<a); h=w/4; x0,y1=X.min()-h,Y.max()+h; W,H=int((X.max()-x0)/h)+2,int((y1-Y.min())/h)+2; m=np.zeros((H,W),'u1'); cv2.fillPoly(m,[np.round(np.column_stack([(X-x0)/h-.5,(y1-Y)/h-.5])*16).astype('i4')],1,shift=4); ii,jj=np.nonzero(m); cx,cy=x0+(jj+.5)*h,y1-(ii+.5)*h; t=math.pi/2-math.radians(5*round(r.az/5)); c=-cx*math.sin(t)+cy*math.cos(t); cv=-X*math.sin(t)+Y*math.cos(t); Jm,Q=np.full((H,W),-1,'i4'),np.zeros((H,W)); Jm[ii,jj]=np.maximum((c-cv.min())//w,0); Q[ii,jj]=cx*math.cos(t)+cy*math.sin(t); n,L,sh=J.pieces(Jm,Q,h,w)
    P=Polygon(np.column_stack([X,Y])); P=P if P.is_valid else P.buffer(0); e,f=np.array([math.cos(t),math.sin(t)]),np.array([-math.sin(t),math.cos(t)]); al=X*math.cos(t)+Y*math.sin(t); Lv=Nv=0
    for q in np.arange(cv.min()+w/2,cv.max()+w/2,w):
        for g in shapely.get_parts(LineString([f*q+e*(al.min()-5),f*q+e*(al.max()+5)]).intersection(P)):
            if g.length>=w: Lv+=g.length; Nv+=1
    O.append(dict(ha=area/1e4,s0=r.s,w=w,L_r=L,N_r=n,L_v=Lv,N_v=Nv,area=area))
S=pd.DataFrame(O); S['key']=S.ha.round(6); D['key']=D.ha.round(6); q=D.merge(S.drop(columns=['ha','w']),on='key'); print(len(q)); T=lambda L,N: ((L+40*N)*q.w)
for e_ in ('r','v'):
    base=T(q[f'L_{e_}'],q[f'N_{e_}'])
    for m_ in ('one','st'): k=q[f'{m_}_L_{e_}'].notna(); print({'r':'raster','v':'vector'}[e_],m_,'time against straight rows along the long axis %.3f'%(T(q[f'{m_}_L_{e_}'],q[f'{m_}_N_{e_}'])[k].sum()/base[k].sum()),'length %.3f'%((q[f'{m_}_L_{e_}']*q.w)[k].sum()/(q[f'L_{e_}']*q.w)[k].sum()))
print('straight rows: raster over vector, length %.3f, passes %.3f'%((q.L_r*q.w).sum()/(q.L_v*q.w).sum(),q.N_r.sum()/q.N_v.sum()), 'length x width over area: raster %.3f vector %.3f'%((q.L_r*q.w).sum()/q.area.sum(),(q.L_v*q.w).sum()/q.area.sum()), 'one contour %.3f %.3f'%((q.one_L_r*q.w).sum()/q.area.sum(),(q.one_L_v*q.w).sum()/q.area.sum()))
