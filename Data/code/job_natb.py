
import sys; sys.path.insert(0, '.'); from natborder import *; import time
what = sys.argv[1]
if what == 'points':
    g = gpd.read_file(CACHE / 'ne/gisco_cntr_01m.geojson')[['CNTR_ID', 'geometry']]; g['geometry'] = shapely.make_valid(g.geometry.values); t = time.time()
    B = border_points(g, 'CNTR_ID'); B['pair'] = pd.factorize(B.a + '-' + B.b)[0]; B.to_pickle(CACHE / 'ne/border_pts.pkl'); print('countries', len(B), B.pair.nunique(), round(time.time() - t), flush=True)
    us = pd.read_pickle(CACHE / 'ne/us_states.pkl'); print(us.columns.tolist(), len(us), flush=True)
if what == 'collect':
    B = pd.read_pickle(CACHE / 'ne/border_pts.pkl'); g = gpd.read_file(CACHE / 'ne/gisco_cntr_01m.geojson'); G = {a: shapely.make_valid(b) for a, b in zip(g.CNTR_ID, g.geometry.values) if a in set(B.a) | set(B.b)}; [shapely.prepare(v) for v in G.values()]
    F = sorted(glob.glob(str(CACHE / 'census2025/*.npy'))); t = time.time(); D = collect(F, B, G); D.to_parquet(CACHE / 'natb_fields.parquet'); print(len(F), len(D), round(time.time() - t), flush=True)
