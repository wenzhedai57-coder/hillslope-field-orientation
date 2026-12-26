
# Row directions of US fields from NAIP aerial photos (0.3-0.6 m, public domain) on the open Planetary Computer archive
import sys; sys.path.insert(0, '.')
from rowlib import *
import json, rasterio, rasterio.windows, threading, pyproj, functools
UAH = {'User-Agent': 'research (field direction study)'}; _T = {'t': None, 'exp': 0}; _L = threading.Lock()
def token():
    with _L:
        if time.time() > _T['exp'] - 300:
            for a in range(6):
                try: r = json.load(urllib.request.urlopen(urllib.request.Request('https://planetarycomputer.microsoft.com/api/sas/v1/token/naip', headers=UAH), timeout=40)); break
                except Exception: time.sleep(5 * (a + 1))
            _T['t'] = r['token']; _T['exp'] = time.time() + 2400
        return _T['t']
def items(lon, lat, n=3):
    q = json.dumps({'collections': ['naip'], 'intersects': {'type': 'Point', 'coordinates': [float(lon), float(lat)]}, 'limit': n, 'sortby': [{'field': 'datetime', 'direction': 'desc'}]}).encode()
    for a in range(5):
        try: return json.load(urllib.request.urlopen(urllib.request.Request('https://planetarycomputer.microsoft.com/api/stac/v1/search', data=q, headers={**UAH, 'Content-Type': 'application/json'}), timeout=60))['features']
        except Exception as e: time.sleep(3 * (a + 1))
    return []
@functools.lru_cache(200)
def tr(crs): return pyproj.Transformer.from_crs(4326, crs, always_xy=True)
def read(it, ll, maxm=420.):
    """grey image, metres per pixel, eroded polygon mask and grid convergence (degrees) of one photo at one field"""
    u = it['assets']['image']['href'] + '?' + token(); c = shapely.get_coordinates(shapely.get_exterior_ring(ll))
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2'):
        with rasterio.open('/vsicurl/' + u) as d:
            t = tr(str(d.crs)); X, Y = t.transform(c[:, 0], c[:, 1]); X, Y = np.asarray(X), np.asarray(Y); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); g = d.transform.a
            x0, x1 = max(X.min() - 4, cx - maxm / 2, d.bounds.left), min(X.max() + 4, cx + maxm / 2, d.bounds.right); y0, y1 = max(Y.min() - 4, cy - maxm / 2, d.bounds.bottom), min(Y.max() + 4, cy + maxm / 2, d.bounds.top)
            if x1 - x0 < 30 or y1 - y0 < 30: return None
            w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([1, 2, 3], window=w); T = d.window_transform(w)
    v = im.astype('f4').mean(0); m = np.zeros(v.shape, 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - T.c) / g, (T.f - Y) / g])).astype('i4')], 1); dt = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt.max()) * g); m = (dt * g > er) & (v > 0)
    x2, y2 = t.transform(c[:, 0].mean(), c[:, 1].mean() + .01); x3, y3 = t.transform(c[:, 0].mean(), c[:, 1].mean()); conv = math.degrees(math.atan2(x2 - x3, y2 - y3))      # azimuth of true north in the grid
    return np.repeat(v[..., None], 3, 2).astype('u1'), g, m, conv
def work_us(ll):
    """best row direction (degrees from true north) among the three latest photos"""
    c = shapely.centroid(ll); best = (np.nan, 0., np.nan, 0., '')
    try:
        for it in items(shapely.get_x(c), shapely.get_y(c)):
            r = read(it, ll)
            if r is None: continue
            im, g, m, conv = r; q = rows(im, g, m)
            if np.isfinite(q[0]) and q[1] > best[1]: best = ((q[0] - conv) % 180, q[1], q[2], q[3], it['properties']['datetime'][:10])
            if best[1] > .6: break
    except Exception as e: return (np.nan, 0., np.nan, -2., repr(e)[:80])
    return best
