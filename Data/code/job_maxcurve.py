
# Do rows curve with the contour in the fields photographed by satellite? Southern Brazil, South Africa, Morocco, Turkiye
import sys; sys.path.insert(0, '.'); from maxarlib import *; from curvelib import *; import warnings, traceback; warnings.filterwarnings('ignore'); import censuslib; censuslib.NMAX = 2
def read(u, ll, maxm=420.):
    c = shapely.get_coordinates(shapely.get_exterior_ring(ll))
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2'):
        with rasterio.open('/vsicurl/' + u) as d:
            t = tr(str(d.crs)); X, Y = map(np.asarray, t.transform(c[:, 0], c[:, 1])); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); g = d.transform.a; x0, x1 = max(X.min() - 4, cx - maxm / 2, d.bounds.left), min(X.max() + 4, cx + maxm / 2, d.bounds.right); y0, y1 = max(Y.min() - 4, cy - maxm / 2, d.bounds.bottom), min(Y.max() + 4, cy + maxm / 2, d.bounds.top)
            if x1 - x0 < 30 or y1 - y0 < 30: return None
            w = rasterio.windows.from_bounds(x0, y0, x1, y1, d.transform).round_offsets().round_lengths(); im = d.read([1, 2, 3], window=w); T = d.window_transform(w)
    v = im.astype('f4').mean(0); ring = np.column_stack([(X - T.c) / g, (T.f - Y) / g]); m = np.zeros(v.shape, 'u1'); cv2.fillPoly(m, [np.round(ring).astype('i4')], 1); dt_ = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt_.max()) * g); m = (dt_ * g > er) & (v > 0); lo, la = c[:, 0].mean(), c[:, 1].mean(); x2, y2 = t.transform(lo, la + .01); x3, y3 = t.transform(lo, la); conv = math.degrees(math.atan2(x2 - x3, y2 - y3)); return im, v.astype('u1'), g, m, conv, T, t, ring
def one2(a):
    n, ll, urls = a; O = []; best = None
    for u, dt in urls[:3]:
        try:
            r = read(u, ll)
            if r is None or r[3].sum() < 200: continue
            q = local(r)
            if q is None: continue
            p = rows(np.repeat(r[1][..., None], 3, 2), r[2], r[3]); e = dict(n=n, date=dt, r=(p[0] - r[4]) % 180, peak=p[1], **q[0]); O.append(e); k = max(e['R1'], e['R2']) * e['nz']
            if best is None or k > best[0]: best = (k, r, q[1], e)
        except Exception: continue
    if best is not None and n in PICK:
        _, r, (i, j, s, con, conv, S), e = best; im = np.moveaxis(r[0], 0, 2)[..., ::-1].astype('u1').copy(); f = 420 / max(im.shape[:2]); b = cv2.resize(im, None, fx=f, fy=f, interpolation=cv2.INTER_AREA if f < 1 else cv2.INTER_CUBIC); lab = cv2.cvtColor(b, cv2.COLOR_BGR2LAB); lab[..., 0] = cv2.createCLAHE(2.5, (6, 6)).apply(lab[..., 0]); cv2.imwrite(f'{CH}/{n:05d}.png', cv2.cvtColor(lab, cv2.COLOR_LAB2BGR)); np.savez(f'{CH}/{n:05d}.npz', ring=r[7] * f, y=(i + .5) * s * f, x=(j + .5) * s * f, con=(con + conv), f=f, g=r[2])
    return O
for ev in sys.argv[1].split(','):
    t0 = time.time(); D = pd.read_pickle(CACHE / f'rowmax/{ev}.pkl'); I = items(ev); I = I[(I.cloud.fillna(0) < 30)]; ix = I.sindex; a, b = ix.query(shapely.points(D.lon, D.lat), predicate='within'); I2 = I.reset_index(drop=True); U = [[] for _ in range(len(D))]
    for i, j in zip(a, b): U[i].append((I2.cloud[j] if np.isfinite(I2.cloud[j]) else 0, I2.url[j], I2.date[j]))
    U = [[(u, d) for _, u, d in sorted(x)] for x in U]; CH = CACHE / f'chips_{ev[:8]}'; os.makedirs(CH, exist_ok=True); un = np.flatnonzero(~(D.peak > .5)); PICK = set(np.random.default_rng(1).choice(un, min(60, len(un)), replace=False).tolist()) | set(np.random.default_rng(2).choice(np.flatnonzero(D.peak > .5), 40, replace=False).tolist()); o = np.lexsort((D.lon, np.floor(D.lat * 5)))
    with cf.ThreadPoolExecutor(8) as ex: R = [e for r in ex.map(one2, [(int(k), D.ll[k], U[k]) for k in o]) for e in r]
    pd.DataFrame(R).to_pickle(CACHE / f'rowmax/{ev}_curve.pkl'); print(ev, len(D), 'fields', len({e['n'] for e in R}), 'seen', round(time.time() - t0), 's', flush=True)
print('done', flush=True)
