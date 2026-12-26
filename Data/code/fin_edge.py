# The two American ways of dividing land where they meet: hillslope fields on both sides of the border between states surveyed in squares and states divided by metes and bounds
import sys; sys.path.insert(0, '.'); from agglib import *; import geopandas as gpd, shapely, pickle, warnings; warnings.filterwarnings('ignore')
MB = set('ME NH VT MA RI CT NY NJ PA DE MD VA WV NC SC GA KY TN'.split()); PL = set('AL AR AZ CA CO FL IA ID IL IN KS LA MI MN MO MS MT ND NE NM NV OH OK OR SD UT WA WI WY'.split())
q = CACHE / 'us_hill.parquet'
if q.exists(): D = pd.read_parquet(q)
else:
    ci = pd.read_csv(CACHE / 'ne/country_index.csv'); us = int(np.flatnonzero(ci.ADM0_A3 == 'USA')[0]) + 1; O = []
    for z in range(10, 20):
        for f in glob.glob(str(CACHE / f'census2025/z{z:02d}_*.npy')):
            E, W = load(f, smin=3)
            if len(E) == 0: continue
            s, th, A, e, ar = cols(E); c = country(E['lon'], E['lat']); k = (s < 40) & (e >= 1.5) & (ar >= 2000) & ((W == 40) | (W == 0)) & (c == us) & (E['lat'] > 24)
            if k.any(): O.append(pd.DataFrame(dict(lon=E['lon'][k], lat=E['lat'][k], dir=(E['az'][k] / 100.).astype('f4'), dn=(E['d45'][k] / 100.).astype('f4'), s=s[k].astype('f4'), th=th[k].astype('f4'), el=e[k].astype('f4'), area=ar[k].astype('f4'))))
    D = pd.concat(O, ignore_index=True); st = pd.read_pickle(CACHE / 'ne/us_states.pkl')[['postal', 'geometry']]; j = gpd.sjoin(gpd.GeoDataFrame(D[['lon']], geometry=gpd.points_from_xy(D.lon, D.lat), crs=4326), gpd.GeoDataFrame(st, geometry='geometry', crs=4326), predicate='within', how='left'); D['st'] = j[~j.index.duplicated()].postal.values; D = D[D.st.isin(PL | MB)].reset_index(drop=True); D.to_parquet(q)
D['pl'] = D.st.isin(PL); D['asp'] = np.minimum(D.dn % 90, 90 - D.dn % 90); D['con'] = (D.th < 15) * 1.; D['down'] = (D.th > 75) * 1.; print('fields', len(D), D.groupby('pl').size().to_dict())
st = gpd.GeoDataFrame(pd.read_pickle(CACHE / 'ne/us_states.pkl')[['postal', 'geometry']], geometry='geometry', crs=4326).to_crs(5070); a = shapely.union_all(st[st.postal.isin(PL)].geometry.values.buffer(200)); b = shapely.union_all(st[st.postal.isin(MB)].geometry.values.buffer(200)); L = shapely.intersection(shapely.boundary(a), b); L = shapely.line_merge(shapely.union_all([g for g in shapely.get_parts(L) if g.length > 500])); print('border km', round(L.length / 1000), 'parts', len(shapely.get_parts(L)))
P = gpd.GeoSeries(gpd.points_from_xy(D.lon, D.lat), crs=4326).to_crs(5070).values; far = shapely.distance(P, L); D['km'] = far / 1000; Q = shapely.get_parts(shapely.segmentize(L, 2000)); pts = np.concatenate([shapely.get_coordinates(g) for g in Q]); lab = []
# stretches of 50 km along the border
from scipy.spatial import cKDTree
off = 0; s50 = []; xy = []
for g in Q:
    n = max(int(g.length // 1000), 1); d = np.linspace(0, g.length, n + 1); xy.append(shapely.get_coordinates(shapely.line_interpolate_point(g, d))); s50.append(off + (d // 50000).astype(int)); off = s50[-1].max() + 1
xy = np.concatenate(xy); s50 = np.concatenate(s50); D['seg'] = s50[cKDTree(xy).query(np.column_stack([shapely.get_x(P), shapely.get_y(P)]))[1]]; D['lab'] = D.seg; print('stretches', off)
def wls(d, NB=1000, seed=3):
    """contrast (hill within 15 degrees of the compass minus 30-45 degrees off) on each side and its difference, adjusted for slope, size and stretch"""
    d = d[(d.asp < 15) | (d.asp >= 30)]; al = (d.asp < 15).values * 1.; pl = d.pl.values * 1.; ls, la = np.log(d.s.values), np.log(d.area.values); X = np.column_stack([al * pl, al, pl, ls, ls ** 2, la, la ** 2, ls * al, la * al]); g = pd.factorize(d.seg)[0]; G = g.max() + 1; X[:, 3:7] -= X[:, 3:7].mean(0); X[:, 7:9] = (np.column_stack([ls, la]) - [ls.mean(), la.mean()]) * al[:, None]
    n = np.bincount(g); dm = lambda v: v - (np.bincount(g, v, minlength=G) / n)[g]; Y = dm(d.con.values); Z = np.column_stack([dm(X[:, j]) for j in range(X.shape[1])]); XX = np.zeros((G, X.shape[1], X.shape[1])); XY = np.zeros((G, X.shape[1]))
    for j in range(X.shape[1]):
        XY[:, j] = np.bincount(g, Z[:, j] * Y, minlength=G)
        for k in range(j, X.shape[1]): XX[:, j, k] = XX[:, k, j] = np.bincount(g, Z[:, j] * Z[:, k], minlength=G)
    be = np.linalg.solve(XX.sum(0), XY.sum(0)); rng = np.random.default_rng(seed); B = []
    for _ in range(NB):
        w = np.bincount(rng.integers(0, G, G), minlength=G)
        try: B.append(np.linalg.solve(np.tensordot(w, XX, 1), w @ XY))
        except np.linalg.LinAlgError: pass
    B = np.array(B); ci = lambda x: np.percentile(x, [2.5, 97.5]).tolist(); return dict(diff=(float(be[0]), *ci(B[:, 0])), older=(float(be[1]), *ci(B[:, 1])), surveyed=(float(be[0] + be[1]), *ci(B[:, 0] + B[:, 1])), stretches=int(G), n=len(d))
def raw(d, NB=1000, seed=4):
    g = pd.factorize(d.seg)[0]; G = g.max() + 1; rng = np.random.default_rng(seed); W = rng.multinomial(G, np.ones(G) / G, size=NB).astype(float); O = {}
    for nm, k in (('surveyed', d.pl.values), ('older', ~d.pl.values)):
        for c, m in (('0-15', (d.asp < 15).values), ('15-30', ((d.asp >= 15) & (d.asp < 30)).values), ('30-45', (d.asp >= 30).values), ('all', np.ones(len(d), bool))): z = k & m; y, n = np.bincount(g[z], d.con.values[z], minlength=G), np.bincount(g[z], minlength=G); b = (W @ y) / np.maximum(W @ n, 1e-9); O[nm, c] = (float(y.sum() / n.sum()), *np.nanpercentile(b, [2.5, 97.5]).tolist(), int(z.sum()))
    return O
if __name__ == '__main__':
    R = {}
    for km in (100, 50, 25): d = D[(D.km < km)]; R[km] = dict(raw=raw(d), fit=wls(d)); print(km, 'km', {f'{a} {b}': [round(x, 3) for x in v[:3]] + [v[3]] for (a, b), v in R[km]['raw'].items()}); print('    adjusted', {k: np.round(v, 3).tolist() if isinstance(v, tuple) else v for k, v in R[km]['fit'].items()}); print('    states', d.groupby('st').size().sort_values(ascending=False).head(14).to_dict(), 'mean slope', d.groupby('pl').s.mean().round(2).to_dict(), 'median ha', (d.groupby('pl').area.median() / 1e4).round(2).to_dict())
    pickle.dump(R, open(CACHE / 'fin_edge.pkl', 'wb')); print('done')
