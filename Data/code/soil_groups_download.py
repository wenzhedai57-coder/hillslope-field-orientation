# World Reference Base classes at 250 m (SoilGrids): the tiles that hold hillslope cropland fields
import sys, pickle, numpy as np, re, subprocess, os
from concurrent.futures import ThreadPoolExecutor
C="./"; os.makedirs(C+'wrb',exist_ok=True); B='https://files.isric.org/soilgrids/latest/data/wrb/'
x=subprocess.run(['curl','-sS','-m','60',B+'MostProbable.vrt'],capture_output=True,text=True).stdout; open(C+'wrb/MostProbable.vrt','w').write(x)
S=re.findall(r'<SourceFilename[^>]*>([^<]+)</SourceFilename>.*?<DstRect xOff="(\d+)" yOff="(\d+)" xSize="(\d+)" ySize="(\d+)"',x,re.S); T={(int(b)//4096,int(a)//4096):f for f,a,b,c,d in S}
G=pickle.load(open(C+'fin_census.pkl','rb'))['G']; i,j=np.nonzero(G[...,0]>0); need=set()
for da in (0.001,.249):
    for do in (0.001,.249):
        la=90-(i*.25+da); lo=-180+j*.25+do; r=((83.999167206-la)/0.0020833330000008749).astype(int); c=((lo+180)/0.0020833330000008749).astype(int); need|=set(zip((r//4096).tolist(),(c//4096).tolist()))
need=[k for k in need if k in T]; print('tiles',len(T),'needed',len(need),flush=True)
def get(k):
    p=C+f'wrb/t_{k[0]}_{k[1]}.tif'
    if os.path.exists(p): return 0
    for q in range(4):
        r=subprocess.run(['curl','-sSf','-m','240','-o',p+'.part',B+T[k]]); 
        if r.returncode==0: os.replace(p+'.part',p); return os.path.getsize(p)
    print('failed',k,T[k],flush=True); return -1
with ThreadPoolExecutor(10) as ex: z=list(ex.map(get,need))
print('done',sum(1 for v in z if v>=0),'failed',sum(1 for v in z if v<0),'MB',sum(v for v in z if v>0)//10**6,flush=True)
