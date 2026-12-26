
import sys; sys.path.insert(0, '.'); from maxarlib import *; import warnings, traceback; warnings.filterwarnings('ignore'); import censuslib; censuslib.NMAX = 2
os.makedirs(CACHE / 'rowmax', exist_ok=True)
for ev in sys.argv[2].split(','):
    p = CACHE / f'rowmax/{ev}.pkl'; t = time.time()
    if p.exists(): continue
    try: D = run(ev, int(sys.argv[1])); D.to_pickle(p); print(ev, len(D), 'rows seen', int((D.peak > .5).sum()) if len(D) else 0, round(time.time() - t), flush=True)
    except Exception: print(ev, 'ERR', traceback.format_exc()[-400:], flush=True); raise
