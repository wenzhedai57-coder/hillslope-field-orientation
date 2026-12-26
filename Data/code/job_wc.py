
import sys, os, glob, time; sys.path.insert(0,'.'); from wclib import *; Y=sys.argv[1]; D=CACHE/f'census{Y}'; O=CACHE/f'census{Y}_wc'; os.makedirs(O,exist_ok=True); t0=time.time()
def f(p):
    q=O/os.path.basename(p)
    if q.exists(): return 0
    E=np.load(p); k=E['s45']>=200; w=np.zeros(len(E),'u1'); w[k]=wclass(E['lon'][k].astype(float),E['lat'][k].astype(float)); np.save(q,w); return 1
idle=0
while idle<int(sys.argv[2]):
    L=[p for p in sorted(glob.glob(str(D/'*.npy'))) if not (O/os.path.basename(p)).exists() and time.time()-os.path.getmtime(p)>20]
    if not L: idle+=1; time.sleep(60); continue
    idle=0; t=time.time()
    with cf.ThreadPoolExecutor(3) as ex: n=sum(ex.map(f,L))
    print(n,'chunks',round(time.time()-t),flush=True)
