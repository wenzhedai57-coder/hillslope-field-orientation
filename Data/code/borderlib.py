
from homelib import *
import geopandas as gpd
def mgrs(lat,lon):
    z=int((lon+180)//6)+1; X,Y=wt('EPSG:4326',f"EPSG:{32600+z if lat>=0 else 32700+z}",[lon],[lat]); col={1:'ABCDEFGH',2:'JKLMNPQR',0:'STUVWXYZ'}[z%3][int(X[0]//1e5)-1]
    row='ABCDEFGHJKLMNPQRSTUV'[(int(Y[0]//1e5)+(0 if z%2 else 5))%20]; return f"{z:02d}{'CDEFGHJKLMNPQRSTUVWX'[int((lat+80)//8)]}{col}{row}_0_0"
def rast(geoms,f,res=20,size=5004):
    """burn lon/lat polygons (list of shapely) as index+1"""
    w,n,crs=f; lab=np.zeros((size,size),'i4'); parts,ix=shapely.get_parts(geoms,return_index=True); ring=shapely.get_exterior_ring(parts); a=-shapely.area(parts); o=np.argsort(a,kind='stable'); ring=ring[o]; ix=ix[o]
    xy=shapely.get_coordinates(ring); X,Y=wt('EPSG:4326',crs,xy[:,0],xy[:,1]); c=np.round(np.column_stack([(np.asarray(X)-w)/res-.5,(n-np.asarray(Y))/res-.5])*16).astype('i4'); k=np.r_[0,np.cumsum(shapely.get_num_coordinates(ring))]
    for j in range(len(ring)): cv2.fillPoly(lab,[c[k[j]:k[j+1]]],int(ix[j])+1,lineType=cv2.LINE_8,shift=4)
    return lab
def hamlets(f,q=(10,50),res=20,size=5004,pad=150):
    w,n,crs=f; bb=transform_bounds(crs,'EPSG:4326',w-3000,n-103080,w+103080,n+3000); B=buildings(*bb); X,Y=wt('EPSG:4326',crs,B[:,0],B[:,1]); N=size+2*pad
    c=((np.asarray(X)-w)/res).astype(int)+pad; r=((n-np.asarray(Y))/res).astype(int)+pad; k=(c>=0)&(c<N)&(r>=0)&(r<N); cnt=np.zeros((N,N),'f4'); np.add.at(cnt,(r[k],c[k]),1); dens=cv2.filter2D(cnt,-1,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(21,21)).astype('f4'),borderType=cv2.BORDER_CONSTANT)
    cut=lambda a:a[pad:-pad,pad:-pad]; d1=cut(cv2.distanceTransform((cnt==0).astype('u1'),cv2.DIST_L2,5)*res); H={i:dens>=i for i in q}; D={i:(cut(cv2.distanceTransform((~H[i]).astype('u1'),cv2.DIST_L2,5)*res) if H[i].any() else None) for i in q}
    return cut(cnt),d1,{i:cut(H[i]) for i in q},D
def season(tile,years):
    """mean over years of quarterly NDVI: dict q -> array"""
    S={q:np.zeros((5004,5004),'f4') for q in (1,2,3,4,'pk')}; N={q:np.zeros((5004,5004),'u1') for q in S}
    def ndv(a):
        r1,r2=mos(tile,*a,'B04'),mos(tile,*a,'B08')
        if r1 is None or r2 is None: return None
        a,b=r1[0].astype('f4'),r2[0].astype('f4'); bad=(a<=-3000)|(b<=-3000)|(a+b<=0); v=(b-a)/np.where(bad,1,a+b); v[bad]=np.nan; return v
    for y in years:
        pk=np.full((5004,5004),np.nan,'f4')
        with cf.ThreadPoolExecutor(2) as ex:
            for q,v in zip((1,2,3,4),ex.map(ndv,[(y,q) for q in (1,2,3,4)])):
                if v is None: continue
                g=np.isfinite(v); S[q]+=np.where(g,v,0); N[q]+=g; np.fmax(pk,v,out=pk)
        g=np.isfinite(pk); S['pk']+=np.where(g,pk,0); N['pk']+=g
    for q in S: S[q]=np.where(N[q]>0,S[q]/np.maximum(N[q],1),np.nan)
    return S
def own_dist(lab,ham,res=20):
    out=np.full(lab.shape,np.nan,'f4'); edge=np.unique(np.r_[lab[0],lab[-1],lab[:,0],lab[:,-1]])
    for i,sl in enumerate(ndi.find_objects(lab)):
        if sl is None or (i+1) in edge: continue
        m=lab[sl]==i+1; h=m&ham[sl]
        if h.any(): out[sl][m]=(cv2.distanceTransform((~h).astype('u1'),cv2.DIST_L2,5)*res)[m]
    return out
def dem20(f,res=20,size=5004):
    w,n,crs=f; tr=from_origin(w,n,res,res); bb=transform_bounds(crs,'EPSG:4326',w,n-size*res,w+size*res,n); out=np.full((size,size),np.nan,'f4')
    for la in range(int(np.floor(bb[1])),int(np.floor(bb[3]))+1):
        for lo in range(int(np.floor(bb[0])),int(np.floor(bb[2]))+1):
            t=f"Copernicus_DSM_COG_10_{'N' if la>=0 else 'S'}{abs(la):02d}_00_{'E' if lo>=0 else 'W'}{abs(lo):03d}_00_DEM"
            for a in range(4):
                try:
                    with rasterio.Env(**ENV):
                        with rasterio.open(f"/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/{t}/{t}.tif") as d:
                            with WarpedVRT(d,crs=crs,transform=tr,width=size,height=size,resampling=Resampling.bilinear,nodata=-9999) as v: q=v.read(1); out=np.where(np.isnan(out)&(q>-9000),q,out)
                    break
                except rasterio.errors.RasterioIOError as ex:
                    if '404' in str(ex) or 'not exist' in str(ex): break
                    time.sleep(1+a)
    return out
def segtab(lab,Y,mask,X,near=(40,300),res=20,cell=25):
    """means on each side of every border segment. Y,X: dict of rasters"""
    e=np.zeros(lab.shape,bool); nb=np.zeros(lab.shape,'i4')
    for ax,sh in ((0,1),(0,-1),(1,1),(1,-1)):
        s=np.roll(lab,sh,ax); 
        if ax==0: s[0 if sh==1 else -1]=lab[0 if sh==1 else -1]
        else: s[:,0 if sh==1 else -1]=lab[:,0 if sh==1 else -1]
        k=(s!=lab)&(s>0)&(lab>0); e|=k; nb=np.where(k&(nb==0),s,nb)
    dist,(ri,ci)=ndi.distance_transform_edt(~e,return_indices=True); dist=(dist*res).astype('f4'); ri=ri.astype('i4'); ci=ci.astype('i4')
    k=np.flatnonzero((mask&(dist>=near[0])&(dist<near[1])&(lab>0)).ravel()); i=lab.ravel()[k]; q=ri.ravel()[k].astype('i8')*lab.shape[1]+ci.ravel()[k]; j=nb.ravel()[q]; ok=(lab.ravel()[q]==i)&(j>0); k,i,q,j=k[ok],i[ok],q[ok],j[ok]
    rc=(q//lab.shape[1])//cell; cc=(q%lab.shape[1])//cell; D=pd.DataFrame({'a':np.minimum(i,j),'b':np.maximum(i,j),'cell':(rc*1000+cc).astype('i4'),'side':(i>j).astype('i1'),'bd':dist.ravel()[k]})
    for nm,v in {**Y,**X}.items(): D[nm]=v.ravel()[k]
    D=D.dropna(subset=list(X)); D['n']=1; g=D.groupby(['a','b','cell','side'],sort=False); T=g.mean().drop(columns='n'); T['n']=g['n'].sum(); return T.reset_index()
def border(tile,polys,years=(2019,2022,2024)):
    f=frame(tile); w,n,crs=f; bb=transform_bounds(crs,'EPSG:4326',w,n-100080,w+100080,n); g=polys.cx[bb[0]:bb[2],bb[1]:bb[3]]; g=g[~g.geometry.is_empty&g.geometry.notna()].reset_index()
    if len(g)<20: return None
    lab=rast(g.geometry.values,f); cnt,d1,H,D=hamlets(f); wc=worldcover(f); crop=(wc==40)&(cnt==0)&(d1>30)&~(cv2.dilate((wc==10).astype('u1'),np.ones((3,3),'u1'))>0); do=own_dist(lab,H[10]); z=dem20(f); zs=cv2.GaussianBlur(z,(0,0),2); sl=np.hypot(np.gradient(zs,20,axis=0),np.gradient(zs,20,axis=1))*100; S=season(tile,years)
    T=segtab(lab,{'pk':S['pk'],'q1':S[1],'q2':S[2],'q3':S[3],'q4':S[4]},crop,{'do':do,'dany':D[10],'elev':z,'slope':sl}); T['tile']=tile; T['va']=g['index'].values[T.a.values-1]; T['vb']=g['index'].values[T.b.values-1]; return T
