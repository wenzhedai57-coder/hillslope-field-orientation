
# Field direction across every land border, at placebo lines, and across the former Iron Curtain with official parcel maps
import sys; sys.path.insert(0, '.'); from natborder import *; from ana import *; import geopandas as gpd, shapely, warnings; warnings.filterwarnings('ignore'); import natborder
B = pd.read_pickle(CACHE / 'ne/border_pts.pkl'); pn = B.drop_duplicates('pair').set_index('pair')[['a', 'b']]; gg = gpd.read_file(CACHE / 'ne/gisco_cntr_01m.geojson'); need = set(B.a) | set(B.b); G = {a: shapely.make_valid(b) for a, b in zip(gg.CNTR_ID, gg.geometry.values) if a in need}; [shapely.prepare(v) for v in G.values()]
if len(sys.argv) > 1 and sys.argv[1] == 'collect': D = collect(sorted(glob.glob(str(CACHE / 'census2025/*.npy'))), B, G); D.to_parquet(CACHE / 'natb_fields.parquet'); del D
N = pd.read_parquet(CACHE / 'natb_fields.parquet'); Q = pairs(N, pn); PLB = pairs(N, pn, cut=20., side=1); out = dict(real=Q, placebo=PLB)
def tau2(b, s, it=60):                               # spread of the true jumps, given each estimate's error (Paule-Mandel)
    t = .01
    for _ in range(it):
        w = 1 / (s ** 2 + t); f = (w * b * b).sum() - len(b); t = max(0, t + f / (w * w * b * b).sum())
    return t
for k, q in (('real', Q), ('placebo', PLB)): print(k, len(q), 'median |jump|', round(q.jump.abs().median(), 3), 'share |t|>2', round((q.t.abs() > 2).mean(), 3), 'sd of true jumps', round(np.sqrt(tau2(q.jump.values, q.se.values)), 3))
_r = np.random.default_rng(5); out['tau'] = {}
for k, q in (('real', Q), ('placebo', PLB)):                     # spread of the true changes, with a bootstrap over borders
    q = q[np.isfinite(q.se) & (q.se > 0)]; pr = q.pair.values; up = np.unique(pr); ix = {u: np.flatnonzero(pr == u) for u in up}; bs = [np.sqrt(tau2(q.jump.values[i], q.se.values[i])) for i in (np.concatenate([ix[u] for u in _r.choice(up, len(up))]) for _ in range(500))]; out['tau'][k] = (float(np.sqrt(tau2(q.jump.values, q.se.values))), *np.percentile(bs, [2.5, 97.5]).tolist(), len(q))
print('spread of true changes', out['tau'])
print(Q.reindex(Q.t.abs().sort_values(ascending=False).index)[['a', 'b', 'na', 'nb', 'Aa', 'Ab', 'jump', 'se', 't', 'haa', 'hab']].head(25).round(3).to_string())
# official parcels
C = gpd.GeoDataFrame({'k': ['AT', 'CZ', 'SK']}, geometry=[G[a] for a in ('AT', 'CZ', 'SK')], crs=4326).to_crs(3035).set_index('k').geometry; L = pd.read_pickle(CACHE / 'ne/de_laender.pkl'); L = gpd.GeoSeries(shapely.make_valid(L.geometry.values), index=L.iso_3166_2, crs=4326).to_crs(3035)
P = {c: prep(pd.read_parquet(CACHE / f'official/{c}.parquet')) for c in ('at', 'cz', 'sk', 'de_th', 'de_by', 'de_he')}
def profile(west, east, line, km=30, step=2.5):
    """binned means of A and a jump estimate with distance to the line (east positive); errors clustered on 10-km stretches"""
    O = []
    for d, sg in ((west, -1), (east, 1)):
        pts = shapely.points(d.x.values, d.y.values); r = shapely.distance(pts, line) / 1000; k = r < km; pos = shapely.line_locate_point(LM, pts[k]) / 1e4 if LM is not None else np.floor(d.x.values[k] / 1e4) * 1000 + np.floor(d.y.values[k] / 1e4); O.append(pd.DataFrame(dict(x=r[k] * sg, A=d.A.values[k], s=d.s.values[k], ha=d.area.values[k] / 1e4, th=d.th.values[k], g=np.floor(d.x.values[k] / 1e4) * 1000 + np.floor(d.y.values[k] / 1e4))))
    D = pd.concat(O, ignore_index=True); D['b'] = np.floor(D.x / step) * step + step / 2; pr = []
    for b, q in D.groupby('b'):
        g = pd.factorize(q.g)[0]; n = np.bincount(g); y = np.bincount(g, q.A); m = y.sum() / n.sum(); pr.append((b, m, np.sqrt(((y - m * n) ** 2).sum()) / n.sum(), len(q), q.ha.mean(), (q.th > 60).mean(), (q.th < 30).mean()))
    h = 20.; k = D[D.x.abs() < h]; t = (k.x > 0).astype(float).values; x = k.x.values; w = 1 - np.abs(x) / h; X = np.column_stack([np.ones(len(k)), t, x, x * t, k.s - 6, np.maximum(k.s - 8, 0)]); XW = X * w[:, None]; Mi = np.linalg.pinv(XW.T @ X); b = Mi @ (XW.T @ k.A.values); e = (k.A.values - X @ b) * w; g = pd.factorize(k.g)[0]; U = np.column_stack([np.bincount(g, X[:, j] * e) for j in range(X.shape[1])]); se = np.sqrt((Mi @ (U.T @ U) @ Mi)[1, 1]); Xr = X[:, :4]; br = np.linalg.pinv((Xr * w[:, None]).T @ Xr) @ ((Xr * w[:, None]).T @ k.A.values); return pd.DataFrame(pr, columns='x A se n ha down con'.split()), (b[1], se, int((t == 0).sum()), int((t == 1).sum()), len(np.unique(g))), tuple(float(v) for v in br)
LM = None; at_cz = shapely.intersection(shapely.boundary(C['AT']), shapely.buffer(C['CZ'], 60)); at_sk = shapely.intersection(shapely.boundary(C['AT']), shapely.buffer(C['SK'], 60)); W_ = shapely.union_all([L['DE-HE'], L['DE-BY']]); inner = shapely.intersection(shapely.boundary(L['DE-TH']), shapely.buffer(W_, 60))
out['atcz'] = profile(P['at'], P['cz'], at_cz); out['atsk'] = profile(P['at'], P['sk'], at_sk); out['inner'] = profile(pd.concat([P['de_he'], P['de_by']]), P['de_th'], inner)
for k in ('atcz', 'atsk', 'inner'): print(k, 'jump', np.round(out[k][1], 3)); print(out[k][0].round(3).T.to_string())
pickle.dump(out, open(CACHE / 'fin_borders.pkl', 'wb')); print('done')
