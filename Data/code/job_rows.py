
import sys; sys.path.insert(0,'.'); import rowlib, pandas as pd, concurrent.futures as cf, time, cv2; cv2.setNumThreads(1)
V=pd.read_pickle(sys.argv[1]); t=time.time(); n=int(sys.argv[3])
with cf.ThreadPoolExecutor(n) as ex: r=list(ex.map(rowlib.work,zip(V.iso,V.ll)))
V['r'],V['peak'],V['second'],V['coh']=zip(*r); V.drop(columns=['ll']).to_pickle(sys.argv[2]); print(len(V),round(time.time()-t))
