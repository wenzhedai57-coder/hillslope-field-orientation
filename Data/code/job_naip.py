
import sys; sys.path.insert(0, '.'); from naiplib import *; import pandas as pd, os, traceback
C = '.'; S = f'{C}/official/us_usda_cropland_smp.pkl'; out = f'{C}/rowdir/us_naip.pkl'
while not (os.path.exists(S) and os.path.exists(f'{C}/official/us_usda_cropland.parquet')): time.sleep(20)
time.sleep(5); V = pd.read_pickle(S); V = V.sample(min(int(sys.argv[1]), len(V)), random_state=11).reset_index(drop=True); t = time.time(); r = []
with cf.ThreadPoolExecutor(6) as ex:
    for i, x in enumerate(ex.map(work_us, list(V.ll))):
        r.append(x)
        if i % 100 == 99: print(i + 1, 'kept', sum(a[1] > .5 for a in r), 'failed', sum(a[3] < 0 for a in r), round(time.time() - t), flush=True)
V['r'], V['peak'], V['second'], V['coh'], V['date'] = zip(*r); V['col'] = 'us'; V.to_pickle(out); print('done', len(V), (V.peak > .5).mean(), round(time.time() - t), flush=True)
