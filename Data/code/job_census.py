
import sys; sys.path.insert(0,'.'); from censuslib import *; import warnings, traceback, os, multiprocessing as mp; warnings.filterwarnings('ignore')
year=int(sys.argv[1]); import censuslib; censuslib.NMAX=9; OUT=CACHE/f'census{year}'; os.makedirs(OUT,exist_ok=True)
def chunk(a):
    z,k,G=a; p=OUT/f'z{z:02d}_{k:04d}.npy'
    if p.exists(): return 0
    t=time.time(); L=[]
    with cf.ThreadPoolExecutor(4) as ex: 
        for g,r in zip(G,ex.map(lambda g:safe(z,g),G)): L.append(r)
    E=np.concatenate(L) if L else np.zeros(0,DT); np.save(p,E); open(CACHE/f'census{year}.log','a').write(f'{z} {k} {len(G)} {len(E)} {time.time()-t:.0f}\n'); return len(E)
def safe(z,g):
    for a in range(3):
        try: return rowgroup(z,g,year)
        except Exception as e: err=traceback.format_exc()[-300:]; time.sleep(2)
    open(CACHE/f'census{year}.log','a').write(f'ERR {z} {g} {err}\n'); raise RuntimeError(f'FTW census failed for zone {z} group {g}: {err}')
if __name__=='__main__':
    W=[]
    for z in sorted(IV[IV.year==year].zone.unique()):
        R,m,S=footer(int(z),year); c=np.column_stack([np.floor((S[:,0]+S[:,2])/2),np.floor((S[:,1]+S[:,3])/2)]); o=np.lexsort((c[:,1],c[:,0])); W+= [(int(z),k,o[i:i+24].tolist()) for k,i in enumerate(range(0,len(o),24))]
    print(len(W),'chunks',flush=True); rng=np.random.default_rng(0); rng.shuffle(W); W=W[::-1] if len(sys.argv)>3 and sys.argv[3]=='reverse' else W
    with mp.get_context('spawn').Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4,maxtasksperchild=12) as p:
        n=0
        for i,x in enumerate(p.imap_unordered(chunk,W)): n+=x
    print('done',n,flush=True)
