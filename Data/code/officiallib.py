
from censuslib import *
import geopandas as gpd, json, pickle
HB='https://data.source.coop/ftw/harmonized-field-data/'
def big(gs):
    out=np.empty(len(gs),dtype=object)
    for i,g in enumerate(gs): out[i]=max(g.geoms,key=lambda a:a.area) if g is not None and g.geom_type in('MultiPolygon','GeometryCollection') and len(g.geoms) else g
    return out
def rings(gs):
    e=shapely.get_exterior_ring(gs); n=shapely.get_num_coordinates(e); xy=shapely.get_coordinates(e); r=np.zeros(len(gs)+1,'i8'); np.cumsum(n,out=r[1:]); return xy,r
def use(c,d):
    """A arable, G grass, P permanent crop, R paddy, U unknown"""
    n=len(d); u=np.full(n,'U')
    if c=='jp': t=d['land_type_en'].astype(str).str.lower(); return np.where(t.str.contains('paddy|rice'),'R',np.where(t.str.contains('field|dry|upland|farm'),'A','U'))
    if c=='hr': t=d['crop:code'].astype(str); return np.where(t=='200','A',np.where(t.isin(['310','320','321']),'G',np.where(t.str.startswith('4'),'P','U')))
    if c in('de_th','de_sax'): 
        k='bnk' if c=='de_th' else 'BEW_ART' if 'BEW_ART' in d else None
        if k: t=d[k].astype(str).str.upper(); return np.where(t.str.startswith(('AL','A')),'A',np.where(t.str.startswith(('GL','DGL','G')),'G','U'))
        return u
    if 'hcat:code' in d and d['hcat:code'].notna().any(): t=d['hcat:code'].astype(str).str[:4]; h=d['hcat:name'].astype(str).str.lower(); return np.where(h.str.contains('fallow|unmaintained|buffer|set.aside')&(t=='3301'),'U',np.where(t=='3301','A',np.where(t=='3302','G',np.where(t=='3303','P','U'))))
    for k in ('crop:name_en','crop:name'):
        if k in d: 
            t=d[k].astype(str).str.lower(); return np.where(t.str.contains('grass|meadow|pasture|wiese|weide|gr.nland|m.hweide|hutung|alm|forage|fallow|brache|forest|tree|orchard|vine|wein|obst|streuobst|shrub|wetland|idle'),'G','A')
    return u
def collection(c,maxrg=110,amin=2000.,seed=0,nkeep=6000):
    u=f'{HB}{c}/latest/{c}.parquet'; n=int(urllib.request.urlopen(urllib.request.Request(u,headers=UA,method='HEAD'),timeout=60).headers['content-length']); m=pq.ParquetFile(HF(u,n)).metadata; nm=[m.schema.column(i).path for i in range(m.num_columns)]; geo=json.loads(m.metadata[b'geo'])['columns']['geometry']; crs=geo.get('crs'); crs=None if crs is None else __import__('pyproj').CRS.from_json_dict(crs)
    rg=np.arange(m.num_row_groups); rng=np.random.default_rng(seed); rg=rg if len(rg)<=maxrg else np.sort(rng.choice(rg,maxrg,replace=False)); cols=['geometry']+[x for x in ('metrics:area','crop:code','crop:name','crop:name_en','hcat:code','hcat:name','land_type_en','home_name','bnk','BEW_ART','admin:country_code') if x in nm]; O=[]; K=[]
    def rd(g):
        for a in range(4):
            try: return pq.ParquetFile(HF(u,n),metadata=m).read_row_group(int(g),columns=cols).to_pandas()
            except Exception as e: err=e; time.sleep(2)
        raise err
    with cf.ThreadPoolExecutor(3) as ex:
        for i in range(0,len(rg),3):
            for d in ex.map(rd,rg[i:i+3]):
                g=big(shapely.from_wkb(d.geometry.values)); ok=np.array([x is not None and x.geom_type=='Polygon' and not x.is_empty for x in g]); d=d[ok].reset_index(drop=True); g=g[ok]
                if crs is not None and not (crs.is_geographic): g=gpd.GeoSeries(g,crs=crs).to_crs(4326).to_numpy(); g=np.array(g,dtype=object)
                xy,rr=rings(g); q=geom(xy,rr,0,len(g)); k=np.isfinite(q[:,0])&(q[:,0]>=amin); d=d[k].reset_index(drop=True); g=g[k]; q=q[k]; s=slopes(q[:,1],q[:,2]); us=use(c,d)
                D=pd.DataFrame({'lon':q[:,1].astype('f4'),'lat':q[:,2].astype('f4'),'area':q[:,0].astype('f4'),'az':q[:,3].astype('f4'),'dir':direction(q).astype('f4'),'el':q[:,4].astype('f4'),'s':s[:,0],'dn':s[:,1],'use':us}); 
                if 'crop:name' in d: D['crop']=d['crop:name'].astype(str).values
                if 'admin:country_code' in d: D['cc']=d['admin:country_code'].astype(str).values
                O.append(D); h=np.flatnonzero((D.s>=3)&(D.s<40)&(D.area>=4000)&(D.area<400000)&np.isin(D.use,['A','P','U'] if (D.use=='A').mean()<.02 else ['A'])); w=min(len(h),max(1,int(np.ceil(nkeep/len(rg)*1.5)))); h=rng.choice(h,w,replace=False) if len(h) else h; T=D.iloc[h].copy(); T['ll']=g[h]; K.append(T)
    O=pd.concat(O,ignore_index=True); K=pd.concat(K,ignore_index=True); O.to_parquet(CACHE/f'official/{c}.parquet'); K.to_pickle(CACHE/f'official/{c}_smp.pkl'); return len(O),len(K),O.use.value_counts().to_dict()
