# Have rows left the edges of fields as satellite steering spread? The same American fields in photographs of 2010-2013 and of 2019 or later.
# Late photographs are averaged down to 1 m, the pixel size of the early ones, and both are read by the detector of the main test.
import sys; sys.path.insert(0, '.'); from naiplib import *; from curvelib import local; import pandas as pd, os, warnings; warnings.filterwarnings('ignore')
C = '.'; PER = {'early': ('2010-01-01T00:00:00Z/2013-12-31T23:59:59Z', 'asc'), 'late': ('2019-01-01T00:00:00Z/2026-12-31T23:59:59Z', 'desc')}
def find(lon, lat, per, n=3):
    q = json.dumps({'collections': ['naip'], 'intersects': {'type': 'Point', 'coordinates': [float(lon), float(lat)]}, 'datetime': PER[per][0], 'limit': n, 'sortby': [{'field': 'datetime', 'direction': PER[per][1]}]}).encode()
    for a in range(5):
        try: return json.load(urllib.request.urlopen(urllib.request.Request('https://planetarycomputer.microsoft.com/api/stac/v1/search', data=q, headers={**UAH, 'Content-Type': 'application/json'}), timeout=60))['features']
        except Exception: time.sleep(3 * (a + 1))
    return None
def read1(it, ll, px=1., maxm=420.):
    """colour and grey image at about 1 m, metres per pixel, eroded mask, convergence, transform and projection (the form that curvelib.local takes)"""
    u = it['assets']['image']['href'] + '?' + token(); c = shapely.get_coordinates(shapely.get_exterior_ring(ll))
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2', GDAL_HTTP_TIMEOUT='60'):
        with rasterio.open('/vsicurl/' + u) as d:
            t = tr(str(d.crs)); X, Y = t.transform(c[:, 0], c[:, 1]); X, Y = np.asarray(X), np.asarray(Y); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); g0 = d.transform.a
            x0, x1 = max(X.min() - 4, cx - maxm / 2, d.bounds.left), min(X.max() + 4, cx + maxm / 2, d.bounds.right); y0, y1 = max(Y.min() - 4, cy - maxm / 2, d.bounds.bottom), min(Y.max() + 4, cy + maxm / 2, d.bounds.top)
            if x1 - x0 < 30 or y1 - y0 < 30: return None
            w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([1, 2, 3], window=w); T = d.window_transform(w)
    im = np.moveaxis(im, 0, 2); g = g0
    if g0 < .95 * px: H, W = im.shape[:2]; n = (max(int(round(W * g0 / px)), 8), max(int(round(H * g0 / px)), 8)); im = cv2.resize(im, n, interpolation=cv2.INTER_AREA); T = T * rasterio.Affine.scale(W / n[0], H / n[1]); g = T.a
    v = im.astype('f4').mean(2); m = np.zeros(v.shape, 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - T.c) / T.a, (T.f - Y) / -T.e])).astype('i4')], 1); dt = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt.max()) * g); m = (dt * g > er) & (v > 0)
    x2, y2 = t.transform(c[:, 0].mean(), c[:, 1].mean() + .01); x3, y3 = t.transform(c[:, 0].mean(), c[:, 1].mean()); conv = math.degrees(math.atan2(x2 - x3, y2 - y3)); return im, v.astype('u1'), g, m, conv, T, t, g0
def one(a):
    n, ll, full = a; c = shapely.centroid(ll); lo, la = shapely.get_x(c), shapely.get_y(c); O = []
    for per in ('early', 'late'):
        its = find(lo, la, per)
        if its is None: O.append(dict(n=n, per=per, err='search')); continue
        if not its: O.append(dict(n=n, per=per, err='no photo')); continue
        keep, best = [], 0.
        for it in its:
            for a_ in range(2):
                try: r = read1(it, ll); e = None; break
                except Exception as ex: r, e = None, repr(ex)[:80]; time.sleep(1)
            if r is None: O.append(dict(n=n, per=per, date=it['properties']['datetime'][:10], err=e or 'edge')); continue
            q = rows(np.repeat(r[1][..., None], 3, 2), r[2], r[3]); d = dict(n=n, per=per, date=it['properties']['datetime'][:10], gsd=float(r[7]), r=(q[0] - r[4]) % 180, peak=q[1], second=q[2], coh=q[3], full=full); O.append(d); keep.append((r, d)); best = max(best, q[1] if np.isfinite(q[0]) else 0.)
            if best > .6 and not full: break
        if best <= .5 or full:                          # no single direction: do rows bend with the contour?
            for r, d in keep:
                try:
                    q = local((r[0], r[1], r[2], r[3], r[4], r[5], r[6], None))
                    if q is not None: d.update({k: q[0][k] for k in ('R1', 'R2', 'phi0', 'az1', 'Aloc', 's15', 'nz', 'nc', 'turn')})
                except Exception as ex: d['err2'] = repr(ex)[:80]
    return O
if __name__ == '__main__':
    U = pd.read_pickle(f'{C}/rowdir/us_rows.pkl'); U['i'] = np.arange(len(U)); full = set(U.sample(600, random_state=11).i); U['t'] = np.floor(U.lat).astype(int) * 1000 + np.floor(U.lon).astype(int); U = U.sort_values(['t', 'i']); lim = int(sys.argv[1]) if len(sys.argv) > 1 else 0; nt = int(sys.argv[2]) if len(sys.argv) > 2 else 14; out = 'steer_test.pkl' if lim else 'steer.pkl'
    if lim: U = U.iloc[:: max(1, len(U) // lim)][:lim]
    R = []; t0 = time.time(); J = [(int(i), ll, i in full) for i, ll in zip(U.i, U.ll)]
    if not lim and os.path.exists(f'{C}/{out}.part'): P = pd.read_pickle(f'{C}/{out}.part'); R = P.to_dict('records'); J = [j for j in J if j[0] not in set(P.n)]; print('already read', P.n.nunique(), 'left', len(J), flush=True)
    with cf.ThreadPoolExecutor(nt) as ex:
        for k, o in enumerate(ex.map(one, J)):
            R += o
            if k % 100 == 99: print(k + 1, len(J), 'photographs', len(R), round(time.time() - t0), flush=True)
            if k % 500 == 499: pd.DataFrame(R).to_pickle(f'{C}/{out}.part')
    Q = pd.DataFrame(R); Q.to_pickle(f'{C}/{out}'); er = Q.get('err', pd.Series(index=Q.index, dtype=object)); print('done', len(Q), er.dropna().value_counts().head(8).to_dict(), 'photographs per period', Q[er.isna()].groupby('per').size().to_dict(), 'fields with any', Q[er.isna()].groupby('per').n.nunique().to_dict(), 'years', Q[er.isna()].groupby(['per', Q.date.str[:4]]).size().to_dict(), 'pixel', Q[er.isna()].groupby('per').gsd.median().to_dict(), round(time.time() - t0), flush=True)
