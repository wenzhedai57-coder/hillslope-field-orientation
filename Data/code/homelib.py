
from tilelib import *
GBA="https://data.source.coop/tge-labs/globalbuildingatlas-lod1/"; _G={}
def gname(lo,la):
    f=lambda v,p,m,w: f"{p if v>=0 else m}{abs(v):0{w}d}"
    return f"{f(lo,'e','w',3)}_{f(la+5,'n','s',2)}_{f(lo+5,'e','w',3)}_{f(la,'n','s',2)}.parquet"
def gfoot(lo,la):
    if (lo,la) in _G: return _G[(lo,la)]
    u=GBA+gname(lo,la)
    try: n=int(urllib.request.urlopen(urllib.request.Request(u,headers=UA,method='HEAD'),timeout=60).headers['content-length'])
    except Exception as e: _G[(lo,la)]=None; print('no building file',u,repr(e)[:60]); return None
    m=pq.ParquetFile(HF(u,n)).metadata; nm=[m.row_group(0).column(i).path_in_schema for i in range(m.num_columns)]; ix=[nm.index('bbox.'+a) for a in ('xmin','ymin','xmax','ymax')]
    S=np.array([[m.row_group(g).column(ix[0]).statistics.min,m.row_group(g).column(ix[1]).statistics.min,m.row_group(g).column(ix[2]).statistics.max,m.row_group(g).column(ix[3]).statistics.max] for g in range(m.num_row_groups)]); _G[(lo,la)]=(u,n,m,S); return _G[(lo,la)]
def buildings(w,s,e,n):
    out=[]
    for lo in range(int(np.floor(w/5))*5,int(np.floor(e/5))*5+1,5):
        for la in range(int(np.floor(s/5))*5,int(np.floor(n/5))*5+1,5):
            r=gfoot(lo,la)
            if r is None: continue
            u,sz,m,S=r; g=np.flatnonzero((S[:,0]<e)&(S[:,2]>w)&(S[:,1]<n)&(S[:,3]>s))
            def one(i):
                t=pq.ParquetFile(HF(u,sz),metadata=m).read_row_group(int(i),columns=['bbox']).column('bbox').combine_chunks(); a=[t.field(k).to_numpy() for k in ('xmin','ymin','xmax','ymax')]; x=(a[0]+a[2])/2; y=(a[1]+a[3])/2; k=(x>=w)&(x<=e)&(y>=s)&(y<=n); ar=(a[2]-a[0])*(a[3]-a[1])*111320*110574*np.cos(np.radians(y)); return np.column_stack([x,y,ar])[k]
            with cf.ThreadPoolExecutor(8) as ex: out+=list(ex.map(one,g))
    return np.concatenate(out) if out else np.zeros((0,3))
def dist_tile(tile,years=(2019,2022,2024),res=20,size=5004):
    wkb,score,(w,n,crs)=tile_polys(tile,2025,900.); lab=label(wkb,w,n,crs)>0
    bb=transform_bounds(crs,'EPSG:4326',w-3000,n-103080,w+103080,n+3000); B=buildings(*bb); X,Y=wt('EPSG:4326',crs,B[:,0],B[:,1]); pad=150; N=size+2*pad
    c=((np.asarray(X)-w)/res).astype(int)+pad; r=((n-np.asarray(Y))/res).astype(int)+pad; k=(c>=0)&(c<N)&(r>=0)&(r<N); cnt=np.zeros((N,N),'f4'); np.add.at(cnt,(r[k],c[k]),1)
    d1=cv2.distanceTransform((cnt==0).astype('u1'),cv2.DIST_L2,5)*res
    ker=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(21,21)).astype('f4'); dens=cv2.filter2D(cnt,-1,ker,borderType=cv2.BORDER_CONSTANT)     # buildings within 200 m
    out={'d1':d1[pad:-pad,pad:-pad],'field':lab,'cnt':cnt[pad:-pad,pad:-pad],'nb':len(B),'wn':(w,n,crs),'nf':len(wkb)}
    for q in (10,50): out[f'd{q}']=(cv2.distanceTransform((dens<q).astype('u1'),cv2.DIST_L2,5)*res)[pad:-pad,pad:-pad] if (dens>=q).any() else np.full((size,size),np.nan,'f4')
    jobs=[(y,q,b) for y in years for q in (1,2,3,4) for b in ('B04','B08')]
    with cf.ThreadPoolExecutor(5) as ex: R=dict(zip(jobs,ex.map(lambda a:mos(tile,*a),jobs)))
    nd=[]
    for y in years:
        L=[]
        for q in (1,2,3,4):
            a,b=R[(y,q,'B04')],R[(y,q,'B08')]
            if a is None or b is None: continue
            a,b=a[0].astype('f4'),b[0].astype('f4'); v=np.where((a>-3000)&(b>-3000)&(a+b>0),(b-a)/(a+b),np.nan); L.append(v)
        if L: nd.append((np.nanmax(L,0),np.nanmin(L,0)))
    out['nmax']=np.nanmean([a for a,_ in nd],0).astype('f4'); out['nmin']=np.nanmean([b for _,b in nd],0).astype('f4'); return out

from rasterio.vrt import WarpedVRT; from rasterio.enums import Resampling; from rasterio.transform import from_origin
def worldcover(wn,res=20,size=5004):
    w,n,crs=wn; tr=from_origin(w,n,res,res); bb=transform_bounds(crs,'EPSG:4326',w,n-size*res,w+size*res,n); out=np.zeros((size,size),'u1')
    for la in range(int(np.floor(bb[1]/3))*3,int(np.floor(bb[3]/3))*3+1,3):
        for lo in range(int(np.floor(bb[0]/3))*3,int(np.floor(bb[2]/3))*3+1,3):
            t=f"{'N' if la>=0 else 'S'}{abs(la):02d}{'E' if lo>=0 else 'W'}{abs(lo):03d}"
            for a in range(4):
                try:
                    with rasterio.Env(**ENV):
                        with rasterio.open(f"/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif",overview_level=0) as d:
                            with WarpedVRT(d,crs=crs,transform=tr,width=size,height=size,resampling=Resampling.nearest) as v: q=v.read(1); out=np.where(out==0,q,out)
                    break
                except rasterio.errors.RasterioIOError as ex:
                    if '404' in str(ex) or 'not exist' in str(ex): break
                    time.sleep(1+a)
    return out
def frame(tile):
    for y,q in ((2024,3),(2023,3),(2022,3),(2024,2),(2022,1)):
        r=mos(tile,y,q,'B04',4)
        if r: return r[1].c,r[1].f,r[2]
    return None
EDG=(0,60,120,200,300,450,700,1000,1500,2200,3500)
def curve(y,crop,D,edges=EDG,res=20,box=250):
    k=np.flatnonzero((crop&np.isfinite(D)&(D<edges[-1])&np.isfinite(y)).ravel()); k=k if len(k)<=2000000 else np.random.default_rng(1).choice(k,2000000,replace=False); r,c=np.divmod(k,y.shape[1]); d=D[r,c]; yy=y[r,c].astype('f8'); b=np.digitize(d,edges)-1; cc=np.unique((r//box)*100+(c//box),return_inverse=True)[1]
    nb_=np.bincount(b,minlength=len(edges)-1); nc=np.bincount(cc); e=np.zeros(len(edges)-1); a=0
    for _ in range(40): a=np.bincount(cc,yy-e[b])/nc; e=np.bincount(b,yy-a[cc],minlength=len(e))/np.maximum(nb_,1)
    return e,nb_,yy.mean()
def pilot(tile,years=(2019,2022,2024),res=20,size=5004):
    f=frame(tile); 
    if f is None: return None
    w,n,crs=f; bb=transform_bounds(crs,'EPSG:4326',w-3000,n-103080,w+103080,n+3000); B=buildings(*bb); X,Y=wt('EPSG:4326',crs,B[:,0],B[:,1]); pad=150; N=size+2*pad
    c=((np.asarray(X)-w)/res).astype(int)+pad; r=((n-np.asarray(Y))/res).astype(int)+pad; k=(c>=0)&(c<N)&(r>=0)&(r<N); cnt=np.zeros((N,N),'f4'); np.add.at(cnt,(r[k],c[k]),1); cut=lambda a:a[pad:-pad,pad:-pad]
    d1=cut(cv2.distanceTransform((cnt==0).astype('u1'),cv2.DIST_L2,5)*res); dens=cv2.filter2D(cnt,-1,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(21,21)).astype('f4'),borderType=cv2.BORDER_CONSTANT)
    D={q:(cut(cv2.distanceTransform((dens<q).astype('u1'),cv2.DIST_L2,5)*res) if (dens>=q).any() else None) for q in (10,50)}; cnt=cut(cnt)
    wc=worldcover(f); crop=(wc==40)&(cnt==0)&(d1>30)&~(cv2.dilate((wc==10).astype('u1'),np.ones((3,3),'u1'))>0)
    mx=np.zeros((size,size),'f4'); mn=np.zeros((size,size),'f4'); ny=0
    def ndv(a):
        r1,r2=mos(tile,*a,'B04'),mos(tile,*a,'B08')
        if r1 is None or r2 is None: return None
        a,b=r1[0].astype('f4'),r2[0].astype('f4'); bad=(a<=-3000)|(b<=-3000)|(a+b<=0); v=(b-a)/np.where(bad,1,a+b); v[bad]=np.nan; return v
    for y in years:
        M=np.full((size,size),-9,'f4'); m_=np.full((size,size),9,'f4'); k=0
        with cf.ThreadPoolExecutor(2) as ex:
            for v in ex.map(ndv,[(y,q) for q in (1,2,3,4)]):
                if v is None: continue
                k+=1; np.fmax(M,v,out=M); np.fmin(m_,v,out=m_)
        if k>=3: M[M<-5]=np.nan; m_[m_>5]=np.nan; mx+=M; mn+=m_; ny+=1
    if ny==0: return None
    mx/=ny; mn/=ny
    o={'tile':tile,'nb':len(B),'crop':float((wc==40).mean()),'lat':(bb[1]+bb[3])/2,'lon':(bb[0]+bb[2])/2,'med_d1':float(np.median(d1[crop])) if crop.any() else np.nan,'med_d10':float(np.median(D[10][crop])) if crop.any() and D[10] is not None else np.nan}
    for q,Dq in ((1,d1),(10,D[10]),(50,D[50])):
        if Dq is None or crop.sum()<20000: continue
        for nm,y in (('max',mx),('min',mn)):
            e,nb_,m=curve(y,crop,Dq); o[f'{nm}_{q}']=e; o[f'n_{q}']=nb_; o[f'mean_{nm}']=m
    return o
