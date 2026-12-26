
import sys; sys.path.insert(0, '.'); from roadlib import *
F = pd.read_pickle(CACHE / 'val_france.pkl').reset_index(drop=True); F['pid'] = np.arange(len(F)); F = F[(F.area >= 2000) & (F.sl >= 1) & (F.sl < 40)]; t = time.time(); r = nearest(F.lon.values, F.lat.values); pd.DataFrame(r, columns=['raz', 'rd', 'rc', 'paz', 'pdist']).assign(pid=F.pid.values).to_parquet(CACHE / 'fr_road.parquet'); print(len(F), np.isfinite(r[:, 0]).mean(), round(time.time() - t))
