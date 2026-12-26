
# Do rows curve with the contour in fields where no single row direction could be read? Local direction of rows against the local contour, American sample
import sys; sys.path.insert(0, '.'); import naiplib; from naiplib import *; from censuslib import slopes; import pandas as pd, os, warnings; warnings.filterwarnings('ignore')
C = '.'; V = pd.read_pickle(f'{C}/rowdir/us_rows.pkl'); V['i'] = np.arange(len(V)); un = V[~(V.peak > .5)]; rd = V[V.peak > .5]; V = pd.concat([un.assign(grp2='unread'), rd.sample(int(sys.argv[1]), random_state=5).assign(grp2='read')]); V['t'] = np.floor(V.lat).astype(int) * 1000 + np.floor(V.lon).astype(int); V = V.sort_values(['t', 'i']).reset_index(drop=True); print(V.grp2.value_counts().to_dict(), flush=True)
CH = f'{C}/chips_us'; os.makedirs(CH, exist_ok=True)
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
def tensor(v, g, m, s1=.35, s2=4., sw=3.):
    G = lambda a, s: cv2.GaussianBlur(a, (0, 0), s); v = v.astype('f4'); M = m.astype('f4'); f = v * M + v[m].mean() * (1 - M); hp = G(f, max(s1 / g, .6)) - G(f, s2 / g); hp = hp / (np.sqrt(G(hp * hp, 8 / g)) + .5); gx = cv2.Sobel(hp, cv2.CV_32F, 1, 0, ksize=3); gy = -cv2.Sobel(hp, cv2.CV_32F, 0, 1, ksize=3); A, B, D = G(gx * gx, sw / g), G(gy * gy, sw / g), G(gx * gy, sw / g); E = np.hypot(A - B, 2 * D); coh = E / (A + B + 1e-6); ph = .5 * np.arctan2(2 * D, A - B) + np.pi / 2; return (90 - np.degrees(ph)) % 180, coh
def local(r):
    im, v, g, m, conv, T, t, ring = r
    if m.sum() * g * g < 600: return None
    az, coh = tensor(v, g, m); w = np.where(m, coh ** 2, 0); s = max(4, int(round(8 / g))); H, W = v.shape[0] // s, v.shape[1] // s
    if H < 2 or W < 2: return None
    B = lambda a: a[:H * s, :W * s].reshape(H, s, W, s).sum((1, 3)); a2 = np.radians(2 * az); ww, cc, ss, nn = B(w), B(w * np.cos(a2)), B(w * np.sin(a2)), B(m.astype('f4')); k = nn > .5 * s * s
    if k.sum() < 6: return None
    i, j = np.nonzero(k); x, y = T.c + (j + .5) * s * g, T.f - (i + .5) * s * g; lo, la = t.transform(x, y, direction='INVERSE'); S = slopes(np.asarray(lo), np.asarray(la)); con = (S[:, 1] + 90) % 180; Z = (cc[k] + 1j * ss[k]) * np.exp(-2j * np.radians(conv)); wk = ww[k]; ok = np.isfinite(con); Z, wk, con = Z[ok], wk[ok], con[ok]; zc = np.exp(2j * np.radians(con)); q = Z * np.conj(zc); cell = np.abs(Z) / np.maximum(wk, 1e-9); d = np.degrees(np.angle(q)) / 2
    R1, R2 = np.abs(Z.sum()) / wk.sum(), np.abs(q.sum()) / wk.sum(); nz = np.abs(Z).sum() / wk.sum(); return dict(R1=float(R1), R2=float(R2), phi0=float(np.degrees(np.angle(q.sum())) / 2), az1=float(np.degrees(np.angle(Z.sum())) / 2 % 180), Aloc=float(q.real.sum() / np.abs(Z).sum()), s15=float(np.abs(Z)[np.abs(d) < 15].sum() / np.abs(Z).sum()), nz=float(nz), coh=float(coh[m].mean()), nc=int(ok.sum()), turn=float(1 - np.abs(zc.sum()) / len(zc)), slope=float(np.nanmedian(S[:, 0]))), (i, j, s, con, conv, S)
def one(a):
    n, ll = a; c = shapely.centroid(ll); O = []; best = None
    try:
        for it in items(shapely.get_x(c), shapely.get_y(c)):
            r = read2(it, ll)
            if r is None: continue
            q = local(r)
            if q is None: continue
            p = rows(np.repeat(r[1][..., None], 3, 2), r[2], r[3]); e = dict(n=n, date=it['properties']['datetime'][:10], r=(p[0] - r[4]) % 180, peak=p[1], **q[0]); O.append(e); key_ = max(e['R1'], e['R2']) * e['nz']
            if best is None or key_ > best[0]: best = (key_, r, q[1], e)
        if best is not None and n in PICK:
            _, r, (i, j, s, con, conv, S), e = best; im = np.moveaxis(r[0], 0, 2)[..., ::-1].copy(); g = r[2]; f = 420 / max(im.shape[:2]); b = cv2.resize(im, None, fx=f, fy=f, interpolation=cv2.INTER_AREA if f < 1 else cv2.INTER_CUBIC); lab = cv2.cvtColor(b, cv2.COLOR_BGR2LAB); lab[..., 0] = cv2.createCLAHE(2.5, (6, 6)).apply(lab[..., 0]); b = cv2.cvtColor(lab, cv2.COLOR_LAB2BGR); cv2.imwrite(f'{CH}/{n:05d}.png', b); np.savez(f'{CH}/{n:05d}.npz', ring=r[7] * f, y=(i + .5) * s * f, x=(j + .5) * s * f, con=(con + conv), f=f, g=g)
    except Exception as ex: return [dict(n=n, err=repr(ex)[:80])]
    return O or [dict(n=n, err='none')]
g_ = np.random.default_rng(9); PICK = set(V[V.grp2 == 'unread'].sample(160, random_state=1).index) | set(V[V.grp2 == 'read'].sample(80, random_state=1).index); R = []; t0 = time.time()
with cf.ThreadPoolExecutor(8) as ex:
    for k, o in enumerate(ex.map(one, list(zip(V.index, V.ll)))):
        R += o
        if k % 100 == 99: print(k + 1, len(V), round(time.time() - t0), flush=True)
Q = pd.DataFrame(R); Q.to_pickle(f'{C}/us_curve.pkl'); V.drop(columns=['ll']).to_pickle(f'{C}/us_curve_smp.pkl'); print('done', len(Q), Q.get('err', pd.Series(dtype=object)).notna().sum(), round(time.time() - t0), flush=True)
