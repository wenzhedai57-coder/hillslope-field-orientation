
import sys, os; sys.path.insert(0,'.'); import rowlib, pandas as pd, numpy as np, concurrent.futures as cf, time, cv2, traceback; cv2.setNumThreads(1); C='.'
MAP=dict(cz='CZE',at='AUT',hr='HRV',de_th='TH',de_by='BY',it_1='ITA',pt='PRT',es='ESP',fr='FRA',de_bw='BW',de_he='HE',de_sax='SN',jp='JPN',us_usda_cropland='USA',be_wal='BEW',si='SVN'); os.makedirs(C+'/rowdir',exist_ok=True); done=set(); t0=time.time(); N=int(sys.argv[1])
while len(done)<len(MAP) and time.time()-t0<4.5*3600:
    k=[c for c in MAP if c not in done and os.path.exists(f'{C}/official/{c}_smp.pkl') and os.path.exists(f'{C}/official/{c}.parquet')]
    if not k: time.sleep(20); continue
    for c in k:
        out=f'{C}/rowdir/{c}.pkl'
        if os.path.exists(out): done.add(c); continue
        try:
            V=pd.read_pickle(f'{C}/official/{c}_smp.pkl'); V=V.sample(min(N,len(V)),random_state=11).reset_index(drop=True); t=time.time()
            with cf.ThreadPoolExecutor(8) as ex: r=list(ex.map(rowlib.work,[(MAP[c],x) for x in V.ll]))
            V['r'],V['peak'],V['second'],V['coh']=zip(*r); V['col']=c; V.to_pickle(out); print(c,len(V),'kept %.2f'%(V.peak>.5).mean(),'failed %.2f'%(V.coh<0).mean(),round(time.time()-t),flush=True)
        except Exception as e: print(c,'ERR',traceback.format_exc()[-300:],flush=True)
        done.add(c)
