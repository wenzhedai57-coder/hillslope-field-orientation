
from orthlib import *
import shapely
def fetch(iso,ll,gsd=.4,maxm=420.):
    """aerial image for a lon/lat polygon; returns grey image, metres per pixel, polygon mask (eroded)"""
    c=shapely.get_coordinates(shapely.get_exterior_ring(ll)); lat=c[:,1].mean(); k=math.cos(math.radians(lat)); X=np.radians(c[:,0])*R0; Y=R0*np.log(np.tan(np.pi/4+np.radians(c[:,1])/2)); p=shapely.centroid(shapely.polygons(np.column_stack([X,Y]))); cx,cy=shapely.get_x(p),shapely.get_y(p); x0,x1=max(X.min()-4/k,cx-maxm/2/k),min(X.max()+4/k,cx+maxm/2/k); y0,y1=max(Y.min()-4/k,cy-maxm/2/k),min(Y.max()+4/k,cy+maxm/2/k); kind,u,q=SRC[iso]
    r=tiles(u,q,x0,y0,x1,y1) if kind=='t' else wms(u,x0,y0,x1,y1,gsd/k)
    if r is None: return None
    im,px,ox,oy=r; m=np.zeros(im.shape[:2],'u1'); cv2.fillPoly(m,[np.round(np.column_stack([(X-ox)/px,(oy-Y)/px])).astype('i4')],1); g=px*k; w=2*float(cv2.distanceTransform(m,cv2.DIST_L2,5).max())*g; er=min(8.,.22*w); m=(cv2.distanceTransform(m,cv2.DIST_L2,5)*g>er)
    if kind=='t':
        a,b=int((x0-ox)/px),int((oy-y1)/px); A,B=int((x1-ox)/px)+1,int((oy-y0)/px)+1; im,m=im[max(b,0):B,max(a,0):A],m[max(b,0):B,max(a,0):A]
    return im,g,m
def rows(im,g,m,s1=.35,s2=4.,sw=3.):
    """dominant line direction (azimuth 0-180), share of oriented energy within 8 deg of it, second peak ratio"""
    if m.sum()*g*g<600: return np.nan,np.nan,np.nan,0.
    v=cv2.cvtColor(im,cv2.COLOR_BGR2GRAY).astype('f4') if im.ndim==3 else im.astype('f4'); M=m.astype('f4'); f=v*M+v[m].mean()*(1-M); hp=cv2.GaussianBlur(f,(0,0),max(s1/g,.6))-cv2.GaussianBlur(f,(0,0),s2/g); sd=np.sqrt(cv2.GaussianBlur(hp*hp,(0,0),8/g))+.5; hp=hp/sd
    gx=cv2.Sobel(hp,cv2.CV_32F,1,0,ksize=3); gy=-cv2.Sobel(hp,cv2.CV_32F,0,1,ksize=3); G=lambda a:cv2.GaussianBlur(a,(0,0),sw/g); A,B,C=G(gx*gx),G(gy*gy),G(gx*gy); D=np.hypot(A-B,2*C); coh=D/(A+B+1e-6); ph=.5*np.arctan2(2*C,A-B)+np.pi/2; az=(90-np.degrees(ph))%180
    a=az[m]; w=coh[m]**2; h=np.bincount(np.minimum(a.astype(int),179),w,minlength=180); h3=np.convolve(np.r_[h[-20:],h,h[:20]],np.hanning(13)/np.hanning(13).sum(),'same')[20:-20]; p=int(np.argmax(h3)); idx=(np.arange(180)-p+90)%180-90; near=np.abs(idx)<=8; pk=(p+.5+(h[near]*idx[near]).sum()/max(h[near].sum(),1e-9))%180; far=np.abs(idx)>25; return pk,h[near].sum()/max(h.sum(),1e-9),h3[far].max()/max(h3[p],1e-9),float(coh[m].mean())
def work(a):
    iso,ll=a
    try:
        r=fetch(iso,ll); return (np.nan,np.nan,np.nan,-1.) if r is None else rows(*r)
    except Exception as e: return (np.nan,np.nan,np.nan,-2.)
