
import numpy as np, pandas as pd, glob, os, sys
from pathlib import Path
CACHE=Path('.')
SB=np.array([0,1,2,3,5,8,12,16,20,30,40,1e9]); CI=np.load(CACHE/'ne/country_002.npy',mmap_mode='r')
def country(lon,lat): return CI[np.clip(((90-lat)/.02).astype(int),0,8999),np.clip(((lon+180)/.02).astype(int),0,17999)]
def load(p,smin=0,wc=True):
    E=np.load(p); q=CACHE/(Path(p).parent.name+'_wc')/os.path.basename(p); W=np.load(q) if wc and q.exists() else np.zeros(len(E),'u1'); k=(E['s45']<65000)&(E['s45']>=smin*100); return E[k],W[k]
def cols(E):
    s=E['s45']/100.; th=np.abs(((E['az']/100.-E['d45']/100.)%180)-90); A=np.cos(2*np.radians(th)); return s,th,A,E['el']/100.,E['area'].astype('f8')     # th: 0 along contour, 90 downhill
def aggregate(files,elmin=1.5,wcmask=(40,),amin=2000.,scmin=0):
    nc=int(CI.max())+1; ns=len(SB)-1; T=np.zeros((nc,ns,2,10)); G=np.zeros((360,720,8)); H=np.zeros((nc,90)); HA=np.zeros((nc,90)); tot=np.zeros(6)
    for p in files:
        E,W=load(p); 
        if len(E)==0: continue
        s,th,A,el,ar=cols(E); c=country(E['lon'],E['lat']); b=np.digitize(s,SB)-1; ok=(ar>=amin)&(E['score']>=scmin); crop=np.isin(W,wcmask)|(W==0) if wcmask else np.ones(len(E),bool); ok&=crop|(s<2); d=(el>=elmin).astype(int); tot+=np.array([ok.sum(),ar[ok].sum(),(ok&(s>=3)).sum(),ar[ok&(s>=3)].sum(),(ok&(s>=3)&(d==1)).sum(),ar[ok&(s>=3)&(d==1)].sum()]); idx=(c.astype('i8')*ns+b)*2+d; M=nc*ns*2
        for j,v in enumerate((np.ones(len(s)),ar,A,A*ar,A*A,th<30,(th<30)*ar,th>60,(th>60)*ar,ar*ar)): T[...,j]+=np.bincount(idx[ok],np.asarray(v,'f8')[ok],minlength=M).reshape(nc,ns,2)
        h=ok&(s>=3)&(s<40)&(d==1); i=((90-E['lat'][h])/.5).astype(int).clip(0,359); jx=((E['lon'][h]+180)/.5).astype(int).clip(0,719); q=i*720+jx
        for j,v in enumerate((np.ones(h.sum()),ar[h],A[h],A[h]*ar[h],(A[h]**2),(th[h]<30)*ar[h],(th[h]>60)*ar[h],s[h]*ar[h])): G[...,j]+=np.bincount(q,v,minlength=360*720).reshape(360,720)
        t2=np.minimum(th[h].astype(int),89); H+=np.bincount(c[h].astype('i8')*90+t2,minlength=nc*90).reshape(nc,90); HA+=np.bincount(c[h].astype('i8')*90+t2,ar[h],minlength=nc*90).reshape(nc,90)
    return dict(T=T,G=G,H=H,HA=HA,tot=tot)
