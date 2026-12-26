
# Direction of rows in US hillslope fields drawn at random from the global map, read from NAIP photographs, with the state of each field
import sys; sys.path.insert(0, '.'); import naiplib; from naiplib import *; from censuslib import footer, IV, HF, slopes, from_wkb, geom, direction, pq; from wclib import wclass; import geopandas as gpd, pandas as pd, os
C = '.'; NG, N1, N2 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); smp = f'{C}/official/us_ftw_smp.pkl'; out = f'{C}/rowdir/us_rows.pkl'; t0 = time.time(); rng = np.random.default_rng(77)
MB = set('ME NH VT MA RI CT NY NJ PA DE MD VA WV NC SC GA KY TN'.split()); PL = set('AL AR AZ CA CO FL IA ID IL IN KS LA MI MN MO MS MT ND NE NM NV OH OK OR SD UT WA WI WY'.split()); st = pd.read_pickle(f'{C}/ne/us_states.pkl')[['postal', 'geometry']]; st = gpd.GeoDataFrame(st, geometry='geometry', crs=4326)
if not os.path.exists(smp):
    G = [(int(z), g) for z in range(10, 20) for g in range(len(footer(int(z), 2025)[2]))]; pick = rng.choice(len(G), min(NG, len(G)), replace=False); print('row groups', len(G), 'drawn', len(pick), flush=True); O = []
    def one(i):
        z, g = G[i]
        for a in range(4):
            try:
                R, m, S = footer(z, 2025); t = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(int(g), columns=['geometry', 'metrics:area']); ar = t.column('metrics:area').to_numpy(); k = (ar >= 4000) & (ar < 4e5)
                if not k.any(): return None
                w = t.column('geometry').to_pandas().values[k]; xy, rr = from_wkb(w); o = geom(xy, rr, 0, len(rr) - 1); ok = np.isfinite(o[:, 0]) & (o[:, 4] >= 1.5) & (o[:, 2] < 49.4) & (o[:, 2] > 24.5)
                if not ok.any(): return None
                P = gpd.GeoDataFrame(dict(i=np.flatnonzero(ok)), geometry=gpd.points_from_xy(o[ok, 1], o[ok, 2]), crs=4326); j = gpd.sjoin(P, st, predicate='within', how='inner').drop_duplicates('i')
                if len(j) == 0: return None
                ix = j.i.values; s = slopes(o[ix, 1], o[ix, 2]); h = (s[:, 0] >= 3) & (s[:, 0] < 40)
                if not h.any(): return None
                ix, s, ps = ix[h], s[h], j.postal.values[h]; wc = wclass(o[ix, 1], o[ix, 2]); c = wc == 40; ix, s, ps = ix[c], s[c], ps[c]; gm = shapely.from_wkb(w[ix]); gm = np.array([max(q.geoms, key=lambda a: a.area) if q.geom_type == 'MultiPolygon' else q for q in gm], dtype=object); d = direction(o[ix])
                return pd.DataFrame(dict(lon=o[ix, 1], lat=o[ix, 2], area=o[ix, 0], az=o[ix, 3], el=o[ix, 4], dir=d, s=s[:, 0], dn=s[:, 1], st=ps, grp=i, ll=gm))
            except Exception as e: err = repr(e)[:100]; time.sleep(2)
        print('failed', i, err, flush=True); return None
    with cf.ThreadPoolExecutor(3) as ex:
        for n, r in enumerate(ex.map(one, pick)):
            if r is not None and len(r): O.append(r)
            if n % 60 == 59: print(n + 1, sum(map(len, O)), round(time.time() - t0), flush=True)
    A = pd.concat(O, ignore_index=True); A['sys'] = np.where(A.st.isin(PL), 'survey', np.where(A.st.isin(MB), 'metes', '')); print('eligible', len(A), A.sys.value_counts().to_dict(), 'groups', A.grp.nunique(), flush=True); V = pd.concat([A[A.sys == k].sample(min(n, (A.sys == k).sum()), random_state=3) for k, n in (('survey', N1), ('metes', N2))]).sample(frac=1, random_state=4).reset_index(drop=True); V.attrs = {}; V.to_pickle(smp); pd.Series(dict(survey=int((A.sys == 'survey').sum()), metes=int((A.sys == 'metes').sum()))).to_csv(f'{C}/us_ftw_eligible.csv')
V = pd.read_pickle(smp); print('sample', len(V), V.sys.value_counts().to_dict(), V.st.value_counts().head(20).to_dict(), flush=True); r = []; t1 = time.time()
with cf.ThreadPoolExecutor(9) as ex:
    for i, x in enumerate(ex.map(work_us, list(V.ll))):
        r.append(x)
        if i % 100 == 99:
            print(i + 1, 'kept', sum(a[1] > .5 for a in r), 'failed', sum(a[3] < 0 for a in r), round(time.time() - t1), flush=True)
        if i % 500 == 499: W = V.iloc[:len(r)].copy(); W['r'], W['peak'], W['second'], W['coh'], W['date'] = zip(*r); W.to_pickle(out + '.part')
V['r'], V['peak'], V['second'], V['coh'], V['date'] = zip(*r); V['col'] = 'us'; V.to_pickle(out); print('done', len(V), (V.peak > .5).mean(), round(time.time() - t1), flush=True)
