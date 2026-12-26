# Hillslope crop fields of four American states with open archives of photographs from before satellite steering
import sys; sys.path.insert(0, '.'); from censuslib import footer, IV, HF, slopes, from_wkb, geom, direction, pq; from wclib import wclass; import numpy as np, geopandas as gpd, pandas as pd, os, shapely, time, concurrent.futures as cf
C = '.'; N = int(sys.argv[1]); PG = 30; ZN = {'KS': (13, 14, 15), 'MN': (14, 15, 16), 'KY': (15, 16, 17), 'PA': (17, 18)}; st = pd.read_pickle(f'{C}/ne/us_states.pkl')[['postal', 'geometry']]; st = gpd.GeoDataFrame(st, geometry='geometry', crs=4326); t0 = time.time(); ALL = []
for s_ in ZN:
    geo = st[st.postal == s_].geometry.values[0]; bx = geo.bounds; G = []
    for z in ZN[s_]:
        S = footer(z, 2025)[2]
        for g in range(len(S)):
            b = S[g]
            if b[0] < bx[2] and b[2] > bx[0] and b[1] < bx[3] and b[3] > bx[1] and shapely.box(*b[:4]).intersection(geo).area > .15 * shapely.box(*b[:4]).area: G.append((z, g))
    rng = np.random.default_rng(31); rng.shuffle(G); O = []; print(s_, 'row groups', len(G), flush=True)
    def one(a):
        z, g = int(a[0]), int(a[1])
        for t_ in range(3):
            try:
                R, m, S = footer(z, 2025); t = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(g, columns=['geometry', 'metrics:area']); ar = t.column('metrics:area').to_numpy(); k = (ar >= 4000) & (ar < 4e5)
                if not k.any(): return None
                w = t.column('geometry').to_pandas().values[k]; xy, rr = from_wkb(w); o = geom(xy, rr, 0, len(rr) - 1); ok = np.isfinite(o[:, 0]) & (o[:, 4] >= 1.5); ix = np.flatnonzero(ok); ix = ix[shapely.contains_xy(geo, o[ix, 1], o[ix, 2])]
                if len(ix) == 0: return None
                ix = np.random.default_rng(g).permutation(ix)[:2500]; s = slopes(o[ix, 1], o[ix, 2]); h = (s[:, 0] >= 3) & (s[:, 0] < 40)
                if not h.any(): return None
                ix, s = ix[h], s[h]; c = wclass(o[ix, 1], o[ix, 2]) == 40; ix, s = ix[c][:PG], s[c][:PG]
                if len(ix) == 0: return None
                gm = shapely.from_wkb(w[ix]); gm = np.array([max(q.geoms, key=lambda a: a.area) if q.geom_type == 'MultiPolygon' else q for q in gm], dtype=object); return pd.DataFrame(dict(lon=o[ix, 1], lat=o[ix, 2], area=o[ix, 0], az=o[ix, 3], el=o[ix, 4], dir=direction(o[ix]), s=s[:, 0], dn=s[:, 1], st=s_, grp=f'{z}_{g}', ll=gm))
            except Exception as e: err = repr(e)[:100]; time.sleep(2)
        print('failed', a, err, flush=True); return None
    with cf.ThreadPoolExecutor(3) as ex:
        for i in range(0, len(G), 6):
            O += [r for r in ex.map(one, G[i:i + 6]) if r is not None]
            if sum(map(len, O)) >= N: break
    A = pd.concat(O, ignore_index=True).iloc[:N]; ALL.append(A); print(s_, len(A), 'fields from', A.grp.nunique(), 'row groups', round(time.time() - t0), 's', flush=True); pd.concat(ALL, ignore_index=True).to_pickle(f'{C}/hist_smp.pkl')
print('done', flush=True)
