
# Row directions of hillslope fields in 0.3-0.6 m open satellite photos (Maxar Open Data Program) for countries without open aerial photos
from censuslib import *
from rowlib import rows
import json, rasterio.windows, pyproj, math, functools, geopandas as gpd
UAH = {'User-Agent': 'research (field direction study)'}; MX = 'https://maxar-opendata.s3.amazonaws.com/events/'
def js(u, tries=4):
    for a in range(tries):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u, headers=UAH), timeout=60))
        except Exception: time.sleep(1.5 * (a + 1))
    return None
def items(ev):
    p = CACHE / f'maxar/{ev}.pkl'
    if p.exists(): return pd.read_pickle(p)
    b = MX + ev + '/collection.json'; c = js(b); ch = [urllib.parse.urljoin(b, l['href']) for l in c['links'] if l['rel'] == 'child']; L = []
    with cf.ThreadPoolExecutor(8) as ex:
        for u, r in zip(ch, ex.map(js, ch)):
            if r: L += [urllib.parse.urljoin(u, l['href']) for l in r['links'] if l['rel'] == 'item']
        O = []
        for u, r in zip(L, ex.map(js, L)):
            if r is None or 'visual' not in r.get('assets', {}): continue
            q = r['properties']; g = shapely.geometry.shape(r['geometry']); O.append(dict(url=urllib.parse.urljoin(u, r['assets']['visual']['href']), date=q.get('datetime', '')[:10], cloud=q.get('tile:clouds_percent', q.get('eo:cloud_cover', np.nan)), gsd=q.get('gsd', q.get('pan_gsd', np.nan)), geometry=g))
    d = gpd.GeoDataFrame(pd.DataFrame(O), geometry='geometry', crs=4326); os.makedirs(CACHE / 'maxar', exist_ok=True); d.to_pickle(p); return d
def fields(I, year=2025, amin=2000., amax=400000., nmax=1200, seed=5):
    """random hillslope elongated fields of the global map inside the photo footprints"""
    U = shapely.union_all(I.geometry.values); w, s, e, n = U.bounds; O = []; shapely.prepare(U)
    for z in range(int((w + 180) // 6) + 1, int((e + 180) // 6) + 2):
        try: R, m, S = footer(z, year)
        except Exception: continue
        g = np.flatnonzero((S[:, 0] < e) & (S[:, 2] > w) & (S[:, 1] < n) & (S[:, 3] > s))
        for i in g:
            if not shapely.intersects(U, shapely.box(*S[i])): continue
            t = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(int(i), columns=['geometry', 'metrics:area']); ar = t.column('metrics:area').to_numpy(); k = (ar >= amin) & (ar < amax); gm = shapely.from_wkb(t.column('geometry').to_pandas().values[k]); c = shapely.centroid(gm); q = shapely.contains(U, c); gm = gm[q]
            if len(gm) == 0: continue
            gm = np.array([max(a.geoms, key=lambda b: b.area) if a.geom_type != 'Polygon' else a for a in gm], dtype=object); xy, rr = from_wkb(shapely.to_wkb(gm)); o = geom(xy, rr, 0, len(gm)); sl = slopes(o[:, 1], o[:, 2]); D = pd.DataFrame(dict(lon=o[:, 1], lat=o[:, 2], area=o[:, 0], az=o[:, 3], el=o[:, 4], dir=direction(o), s=sl[:, 0], dn=sl[:, 1])); D['ll'] = gm; O.append(D[(D.s >= 3) & (D.s < 40)])
    D = pd.concat(O, ignore_index=True) if O else pd.DataFrame(); return D.sample(min(nmax, len(D)), random_state=seed).reset_index(drop=True) if len(D) else D
@functools.lru_cache(100)
def tr(crs): return pyproj.Transformer.from_crs(4326, crs, always_xy=True)
def one(a):
    ll, urls, maxm = a; best = (np.nan, 0., np.nan, 0., ''); c = shapely.get_coordinates(shapely.get_exterior_ring(ll))
    for u, dt in urls[:3]:
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2'):
                with rasterio.open('/vsicurl/' + u) as d:
                    t = tr(str(d.crs)); X, Y = map(np.asarray, t.transform(c[:, 0], c[:, 1])); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); g = d.transform.a
                    x0, x1 = max(X.min() - 4, cx - maxm / 2, d.bounds.left), min(X.max() + 4, cx + maxm / 2, d.bounds.right); y0, y1 = max(Y.min() - 4, cy - maxm / 2, d.bounds.bottom), min(Y.max() + 4, cy + maxm / 2, d.bounds.top)
                    if x1 - x0 < 30 or y1 - y0 < 30: continue
                    w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([1, 2, 3], window=w); T = d.window_transform(w)
        except Exception: continue
        v = im.astype('f4').mean(0); m = np.zeros(v.shape, 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - T.c) / g, (T.f - Y) / g])).astype('i4')], 1); dt_ = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt_.max()) * g); m = (dt_ * g > er) & (v > 0)
        if m.sum() < 200: continue
        q = rows(np.repeat(v[..., None], 3, 2).astype('u1'), g, m); lo, la = c[:, 0].mean(), c[:, 1].mean(); x2, y2 = t.transform(lo, la + .01); x3, y3 = t.transform(lo, la); conv = math.degrees(math.atan2(x2 - x3, y2 - y3))
        if np.isfinite(q[0]) and q[1] > best[1]: best = ((q[0] - conv) % 180, q[1], q[2], q[3], dt)
    return best
def run(ev, nmax=1200, thr=6):
    I = items(ev); I = I[(I.cloud.fillna(0) < 30)]; D = fields(I, nmax=nmax)
    if len(D) == 0: return D
    ix = I.sindex; P = shapely.points(D.lon, D.lat); a, b = ix.query(P, predicate='within'); I2 = I.reset_index(drop=True); U = [[] for _ in range(len(D))]
    for i, j in zip(a, b): U[i].append((I2.cloud[j] if np.isfinite(I2.cloud[j]) else 0, I2.url[j], I2.date[j]))
    U = [[(u, d) for _, u, d in sorted(x)] for x in U]
    with cf.ThreadPoolExecutor(thr) as ex: r = list(ex.map(one, [(ll, u, 420.) for ll, u in zip(D.ll, U)]))
    D['r'], D['peak'], D['second'], D['coh'], D['date'] = zip(*r); D['ev'] = ev; return D
