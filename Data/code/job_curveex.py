
import sys; sys.path.insert(0, '.'); import naiplib; from naiplib import *; import pandas as pd, pickle, warnings; warnings.filterwarnings('ignore')
C = '.'
def read2(it, ll, maxm=420.):
    u = it['assets']['image']['href'] + '?' + token(); c = shapely.get_coordinates(shapely.get_exterior_ring(ll))
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2'):
        with rasterio.open('/vsicurl/' + u) as d:
            t = tr(str(d.crs)); X, Y = t.transform(c[:, 0], c[:, 1]); X, Y = np.asarray(X), np.asarray(Y); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); g = d.transform.a
            x0, x1 = max(X.min() - 4, cx - maxm / 2, d.bounds.left), min(X.max() + 4, cx + maxm / 2, d.bounds.right); y0, y1 = max(Y.min() - 4, cy - maxm / 2, d.bounds.bottom), min(Y.max() + 4, cy + maxm / 2, d.bounds.top)
            if x1 - x0 < 30 or y1 - y0 < 30: return None
            w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([1, 2, 3], window=w); T = d.window_transform(w)
    v = im.astype('f4').mean(0); m = np.zeros(v.shape, 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - T.c) / g, (T.f - Y) / g])).astype('i4')], 1); dt = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt.max()) * g); m = (dt * g > er) & (v > 0)
    x2, y2 = t.transform(c[:, 0].mean(), c[:, 1].mean() + .01); x3, y3 = t.transform(c[:, 0].mean(), c[:, 1].mean()); conv = math.degrees(math.atan2(x2 - x3, y2 - y3)); return im, v.astype('u1'), g, m, conv, T, t, np.column_stack([(X - T.c) / g, (T.f - Y) / g])

S = pd.read_pickle(f'{C}/us_curve_smp.pkl'); F = pd.read_pickle(f'{C}/rowdir/us_rows.pkl'); Q = pd.read_pickle(f'{C}/us_curve.pkl'); Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz; b = Q.sort_values('key').groupby('n').tail(1).set_index('n'); O = []
for n in (842, 406, 546, 1455, 35, 717):
    i = int(S.i.loc[n]); ll = F.ll.values[i]; c = shapely.centroid(ll); want = b.date[n]
    for it in items(shapely.get_x(c), shapely.get_y(c)):
        if it['properties']['datetime'][:10] != want: continue
        r = read2(it, ll); im = np.moveaxis(r[0], 0, 2).astype('u1'); O.append(dict(n=n, im=im[..., ::-1].copy(), ring=r[7], g=r[2], date=want, s=float(F.s.values[i]), st=F.st.values[i], lon=float(shapely.get_x(c)), lat=float(shapely.get_y(c)))); print(n, im.shape, r[2], want, F.st.values[i], round(float(F.s.values[i]), 1), flush=True); break
pickle.dump(O, open(f'{C}/curve_examples_all.pkl', 'wb')); print('done')
