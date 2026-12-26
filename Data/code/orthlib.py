
import numpy as np, cv2, urllib.request, urllib.parse, time, math, io, concurrent.futures as cf
R0=6378137.
def merc(lon,lat): return R0*math.radians(lon),R0*math.log(math.tan(math.pi/4+math.radians(lat)/2))
def get(u,tries=3):
    for a in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research (field direction study)'}),timeout=60).read()
        except Exception as e: err=e; time.sleep(1.5*(a+1))
    return None
def dec(b): 
    im=cv2.imdecode(np.frombuffer(b,'u1'),cv2.IMREAD_COLOR) if b else None; return im
def tiles(url,z,x0,y0,x1,y1):
    """mosaic of web-mercator tiles covering a box; returns image, pixel size, origin"""
    n=2**z; s=2*math.pi*R0/n; tx0,tx1=int((x0+math.pi*R0)//s),int((x1+math.pi*R0)//s); ty0,ty1=int((math.pi*R0-y1)//s),int((math.pi*R0-y0)//s); out=np.zeros(((ty1-ty0+1)*256,(tx1-tx0+1)*256,3),'u1')
    for i in range(tx0,tx1+1):
        for j in range(ty0,ty1+1):
            im=dec(get(url.format(z=z,x=i,y=j)))
            if im is None: return None
            out[(j-ty0)*256:(j-ty0+1)*256,(i-tx0)*256:(i-tx0+1)*256]=im[:256,:256]
    return out,s/256,tx0*s-math.pi*R0,math.pi*R0-ty0*s
def wms(url,x0,y0,x1,y1,px):
    w,h=int((x1-x0)/px),int((y1-y0)/px); im=dec(get(url.format(bbox=f'{x0:.2f},{y0:.2f},{x1:.2f},{y1:.2f}',w=w,h=h))); return None if im is None else (im,px,x0,y1)
SRC={'AUT':('t','https://mapsneu.wien.gv.at/basemap/bmaporthofoto30cm/normal/google3857/{z}/{y}/{x}.jpeg',17),
'CHE':('t','https://wmts.geo.admin.ch/1.0.0/ch.swisstopo.swissimage/default/current/3857/{z}/{x}/{y}.jpeg',17),
'JPN':('t','https://cyberjapandata.gsi.go.jp/xyz/seamlessphoto/{z}/{x}/{y}.jpg',17),
'ESP':('w','https://www.ign.es/wms-inspire/pnoa-ma?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=OI.OrthoimageCoverage&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg',.5),
'FRA':('w','https://data.geopf.fr/wms-r/wms?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=HR.ORTHOIMAGERY.ORTHOPHOTOS&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg',.5),
'CZE':('w','https://ags.cuzk.cz/arcgis1/services/ORTOFOTO/MapServer/WMSServer?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=0&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg',.5)}
SRC.update({'BY': ('w', 'https://geoservices.bayern.de/od/wms/dop/v1/dop20?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=by_dop20c&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'BW': ('w', 'https://owsproxy.lgl-bw.de/owsproxy/ows/WMS_LGL-BW_ATKIS_DOP_20_C?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=IMAGES_DOP_20_RGB&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'TH': ('w', 'https://www.geoproxy.geoportal-th.de/geoproxy/services/DOP20?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=th_dop&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'SN': ('w', 'https://geodienste.sachsen.de/wms_geosn_dop-rgb/guest?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=sn_dop_020&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'HE': ('w', 'https://www.gds-srv.hessen.de/cgi-bin/lika-services/ogc-free-images.ows?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=he_dop_rgb&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'SVN': ('w', 'https://ipi.eprostor.gov.si/wms-si-gurs-dts/wms?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=SI.GURS.ZPDZ:DOF025&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'HRV': ('w', 'https://geoportal.dgu.hr/services/inspire/orthophoto_2021_2022/wms?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=OI.OrthoimageCoverage&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'PRT': ('w', 'https://cartografia.dgterritorio.gov.pt/wms/ortos2018?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=Ortos2018-RGB&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'BEW': ('w', 'https://geoservices.wallonie.be/arcgis/services/IMAGERIE/ORTHO_LAST/MapServer/WMSServer?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=0&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'ITA': ('w', 'http://wms.pcn.minambiente.it/ogc?map=/ms_ogc/WMS_v1.3/raster/ortofoto_colore_12.map&SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=OI.ORTOIMMAGINI.2012&STYLES=&CRS=EPSG:3857&BBOX={bbox}&WIDTH={w}&HEIGHT={h}&FORMAT=image/jpeg', 0.5), 'USA': ('w', 'https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPPlus/ImageServer/exportImage?bbox={bbox}&bboxSR=3857&imageSR=3857&size={w},{h}&format=jpg&f=image', 0.6), 'TWN': ('t', 'https://wmts.nlsc.gov.tw/wmts/PHOTO2/default/GoogleMapsCompatible/{z}/{y}/{x}', 18)})
def patch(iso,lon,lat,L,W,az,maxm=500.):
    """aerial image around a field; ground metres are mercator metres times cos(lat)"""
    k=math.cos(math.radians(lat)); half=min(max(L,W)/2*1.05,maxm/2)/k; x,y=merc(lon,lat); kind,u,q=SRC[iso]; r=tiles(u,q,x-half,y-half,x+half,y+half) if kind=='t' else wms(u,x-half,y-half,x+half,y+half,q/k)
    if r is None: return None
    im,px,ox,oy=r; return im,px*k,(x-ox)/px,(oy-y)/px       # ground metres per pixel, field centre in pixels
def rowdir(im,g,cx,cy,L,W,az,f=.72,lo=.8,hi=6.):
    """dominant line direction (azimuth 0-180) inside the field core and its coherence"""
    v=cv2.cvtColor(im,cv2.COLOR_BGR2GRAY).astype('f4'); b=cv2.GaussianBlur(v,(0,0),lo/2.355/g if lo/2.355/g>.3 else .3)-cv2.GaussianBlur(v,(0,0),hi/2.355/g); h,w=v.shape; yy,xx=np.mgrid[0:h,0:w]; dx=(xx-cx)*g; dy=-(yy-cy)*g; a=math.radians(az); u=dx*math.sin(a)+dy*math.cos(a); t=dx*math.cos(a)-dy*math.sin(a); m=(np.abs(u)<f*L/2)&(np.abs(t)<f*W/2)
    if m.sum()<400: return np.nan,np.nan,int(m.sum())
    gx=cv2.Sobel(b,cv2.CV_32F,1,0,ksize=3); gy=-cv2.Sobel(b,cv2.CV_32F,0,1,ksize=3); mag=np.hypot(gx,gy)[m]; c=np.minimum(1,np.percentile(mag,95)/np.maximum(mag,1e-6)); X,Y=gx[m]*c,gy[m]*c; A,B,C=(X*X).sum(),(Y*Y).sum(),(X*Y).sum(); ph=.5*math.atan2(2*C,A-B); coh=math.hypot(A-B,2*C)/(A+B+1e-9); return (math.degrees(math.atan2(math.cos(ph+math.pi/2),math.sin(ph+math.pi/2))))%180,coh,int(m.sum())
def one(a):
    iso,lon,lat,L,W,az=a
    try:
        p=patch(iso,lon,lat,L,W,az)
        if p is None: return np.nan,np.nan,0
        return rowdir(*p,L,W,az)
    except Exception as e: return np.nan,np.nan,-1
