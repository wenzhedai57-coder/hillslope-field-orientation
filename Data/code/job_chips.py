
# Example photos for the supplementary figures: field, rows found in the photo, slope direction
import sys; sys.path.insert(0, '.'); import naiplib; from naiplib import *; import pandas as pd, pickle
C = '.'; MAP = dict(at='AUT', cz='CZE', de_by='BY', es='ESP', fr='FRA', pt='PRT', de_he='HE', de_sax='SN'); O = []
def rgb_us(ll, date):
    c = shapely.centroid(ll)
    for it in items(shapely.get_x(c), shapely.get_y(c)):
        if it['properties']['datetime'][:10] != date: continue
        u = it['assets']['image']['href'] + '?' + token(); p = shapely.get_coordinates(shapely.get_exterior_ring(ll))
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
            with rasterio.open('/vsicurl/' + u) as d:
                X, Y = map(np.asarray, tr(str(d.crs)).transform(p[:, 0], p[:, 1])); x0, x1, y0, y1 = X.min() - 15, X.max() + 15, Y.min() - 15, Y.max() + 15
                if x0 < d.bounds.left or x1 > d.bounds.right or y0 < d.bounds.bottom or y1 > d.bounds.top: return None
                w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([3, 2, 1], window=w).transpose(1, 2, 0); T = d.window_transform(w); return im, d.transform.a, np.column_stack([(X - T.c) / T.a, (T.f - Y) / T.a])
    return None
def rgb(iso, ll):
    c = shapely.get_coordinates(shapely.get_exterior_ring(ll)); lat = c[:, 1].mean(); k = math.cos(math.radians(lat)); X = np.radians(c[:, 0]) * R0; Y = R0 * np.log(np.tan(np.pi / 4 + np.radians(c[:, 1]) / 2)); b = 15 / k; x0, x1, y0, y1 = X.min() - b, X.max() + b, Y.min() - b, Y.max() + b; kind, u, q = SRC[iso]; r = tiles(u, q, x0, y0, x1, y1) if kind == 't' else wms(u, x0, y0, x1, y1, .4 / k)
    if r is None: return None
    im, px, ox, oy = r; P = np.column_stack([(X - ox) / px, (oy - Y) / px]); a, d = max(int((x0 - ox) / px), 0), max(int((oy - y1) / px), 0); A, D = int((x1 - ox) / px) + 1, int((oy - y0) / px) + 1; return im[d:D, a:A], px * k, P - [a, d]
V = pd.read_pickle(f'{C}/rowdir/us_naip.pkl'); L = [('us_naip', V)] + [(c, pd.read_pickle(f'{C}/rowdir/{c}.pkl')) for c in MAP]
for c, d in L:
    d = d[(d.peak > .72) & (d.area.between(1.2e4, 9e4)) & (d.s.between(4, 14)) & (d.el.between(1.3, 3.2))]; d = d.sample(min(7, len(d)), random_state=5); n = 0
    for _, r in d.iterrows():
        try: q = rgb_us(r.ll, r.date) if c == 'us_naip' else rgb(MAP[c], r.ll)
        except Exception as e: print(c, repr(e)[:80]); continue
        if q is None or min(q[0].shape[:2]) < 60: continue
        O.append(dict(c=c, im=q[0], g=q[1], P=q[2], r=r.r, dir=r.dir, dn=r.dn, s=r.s, lon=r.lon, lat=r.lat, area=r.area, peak=r.peak)); n += 1
    print(c, n, flush=True)
pickle.dump(O, open(f'{C}/chips.pkl', 'wb')); print('done', len(O))
