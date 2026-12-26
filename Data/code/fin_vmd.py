# Inside one state: the Virginia Military District of Ohio, sold by metes and bounds, against the surveyed land on its other sides (as in Libecap and Lueck 2011)
import sys, json, urllib.request, urllib.parse, os, time; sys.path.insert(0, '.'); import numpy as np, pandas as pd, shapely, shapely.geometry, pickle; from agglib import CACHE
B = 'https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer'; UA = {'User-Agent': 'research (field direction study)'}
def river(name, box, layers=(4, 6)):
    p = CACHE / f'river_{name.replace(" ", "_")}.pkl'
    if p.exists(): return pickle.load(open(p, 'rb'))
    for la in layers:
        for tr in range(3):
            try:
                O, off = [], 0
                while True:
                    q = urllib.parse.urlencode(dict(where=f"gnis_name='{name}'", geometry=','.join(map(str, box)), geometryType='esriGeometryEnvelope', inSR=4326, spatialRel='esriSpatialRelIntersects', outFields='gnis_name', outSR=4326, geometryPrecision=5, resultOffset=off, resultRecordCount=500, f='geojson')); d = json.load(urllib.request.urlopen(urllib.request.Request(f'{B}/{la}/query?{q}', headers=UA), timeout=120)); F = d.get('features', []); O += [shapely.geometry.shape(f['geometry']) for f in F if f['geometry']]; off += len(F)
                    if len(F) < 500: break
                if O: pickle.dump(O, open(p, 'wb')); print(name, 'layer', la, len(O), shapely.union_all(O).bounds, flush=True); return O
                break
            except Exception as e: print(name, la, repr(e)[:80], flush=True); time.sleep(4)
    return []
SCI = river('Scioto River', (-84.6, 38.5, -82.8, 40.9), (6, 4)); LM = river('Little Miami River', (-84.6, 38.9, -83.4, 40.0))
if not LM or not SCI: sys.exit('no river')
def lon_of(G, side):
    """longitude of a river at each hundredth of a degree of latitude"""
    P = np.concatenate([shapely.get_coordinates(shapely.segmentize(g, .001)) for g in G]); k = np.round(P[:, 1] * 100).astype(int); s = pd.Series(P[:, 0]).groupby(k); return s.median()
s, l = lon_of(SCI, 1), lon_of(LM, 0); print('Scioto', s.index.min() / 100, s.index.max() / 100, 'Little Miami', l.index.min() / 100, l.index.max() / 100, 'source at', round(float(l.iloc[-1]), 3))
D = pd.read_parquet(CACHE / 'us_hill.parquet'); D = D[(D.st == 'OH') & (D.lat < 40.2)].reset_index(drop=True); la = np.round(D.lat * 100).astype(int); top = int(l.index.max()); src = (float(l.loc[top]), top / 100); sci = la.map(s).interpolate().values; west = la.map(l); y = D.lat.values; line = src[0] + (y - src[1]) / (40.55 - src[1]) * (-83.90 - src[0]); mouth = l.index.min() / 100; west = np.where(y < mouth, -90., np.where(y > src[1], line, west.values)); D['w'], D['e'] = west, sci; D = D[np.isfinite(D.w) & np.isfinite(D.e)].reset_index(drop=True); k = 111.32 * np.cos(np.radians(D.lat)); dw, de = (D.lon - D.w) * k, (D.e - D.lon) * k; D['ins'] = (dw > 0) & (de > 0); D['km'] = np.where(D.ins, np.minimum(dw, de), np.where(dw <= 0, -dw, -de)); print('Ohio fields', len(D), 'inside', int(D.ins.sum()))
D['asp'] = np.minimum(D.dn % 90, 90 - D.dn % 90); D['con'] = (D.th < 15) * 1.; D['card'] = np.minimum(D.dir % 90, 90 - D.dir % 90); D['pl'] = ~D.ins; D['seg'] = np.floor(D.lat / .15).astype(int) * 1000 + np.floor(-D.lon / .2).astype(int); D['band'] = np.floor(D.lat / .25).astype(int); O = {}
rng = np.random.default_rng(5)
for km in (60, 30, 15):
    d = D[(D.km > .3) & (D.km < km)]; g = pd.factorize(d.seg)[0]; G = g.max() + 1; W = rng.multinomial(G, np.ones(G) / G, size=1000).astype(float); T = {}
    for nm, z in (('surveyed', d.pl.values), ('metes', ~d.pl.values)):
        for c, m in (('compass', None), ('0-15', (d.asp < 15).values), ('15-30', ((d.asp >= 15) & (d.asp < 30)).values), ('30-45', (d.asp >= 30).values), ('all', np.ones(len(d), bool))):
            v = (d.card < 5).values * 1. if m is None else d.con.values; q = z if m is None else z & m; a, n = np.bincount(g[q], v[q], minlength=G), np.bincount(g[q], minlength=G); b = (W @ a) / np.maximum(W @ n, 1e-9); T[nm, c] = (float(a.sum() / n.sum()), *np.nanpercentile(b, [2.5, 97.5]).tolist(), int(n.sum()), b)
    cs, cm = T['surveyed', '0-15'][4] - T['surveyed', '30-45'][4], T['metes', '0-15'][4] - T['metes', '30-45'][4]; p = lambda x: [round(float(v), 3) for v in np.nanpercentile(x, [2.5, 97.5])]; O[km] = dict(T={k: v[:4] for k, v in T.items()}, contrast=dict(surveyed=(T['surveyed', '0-15'][0] - T['surveyed', '30-45'][0], *p(cs)), metes=(T['metes', '0-15'][0] - T['metes', '30-45'][0], *p(cm)), diff=(T['surveyed', '0-15'][0] - T['surveyed', '30-45'][0] - T['metes', '0-15'][0] + T['metes', '30-45'][0], *p(cs - cm))), cells=int(G), slope=d.groupby('ins').s.mean().to_dict(), ha=(d.groupby('ins').area.median() / 1e4).to_dict())
    print(km, 'km', {f'{a} {b}': [round(x, 3) for x in v[:3]] + [v[3]] for (a, b), v in O[km]['T'].items()}); print('    contrast', {k: np.round(v, 3).tolist() for k, v in O[km]['contrast'].items()}, 'cells', G, 'slope', O[km]['slope'], 'ha', O[km]['ha'])
pickle.dump(O, open(CACHE / 'fin_vmd.pkl', 'wb')); print('done')
