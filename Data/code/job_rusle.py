
import sys; sys.path.insert(0, '.'); from rusle import *; import time, resource
t = time.time(); f, P, L = load_turn(); print(len(f), f.blk.nunique(), 'wc known', round(float((f.wc > 0).mean()), 3), round(time.time() - t), flush=True)
f = base(f); f['cc'] = country(f.lon.values, f.lat.values); f.to_parquet(CACHE / 'turn_base.parquet'); np.save(CACHE / 'turn_P.npy', P); np.save(CACHE / 'turn_L.npy', L); print('done', round(time.time() - t), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 'GB', flush=True)
