# One and the same drivable path for soil and time: straight rows in 36 directions, rows parallel to one contour line, and rows laid out anew below every grass strip.
# Counts passes, short rows and overlaps on a fine grid inside real field outlines; soil loss from the angle between the path and the local contour.
import sys; sys.path.insert(0, '.'); from censuslib import footer, HF, pq, from_wkb, grads; from turnlib import sfac, mexp, PX, PY, LX, LY; import numpy as np, pandas as pd, numba as nb, contourpy, math, glob, os, time, cv2, shapely, traceback, multiprocessing as mp; from scipy.spatial import cKDTree
C = '.'; WC = ((1e4, 3.), (5e4, 6.), (2e5, 9.), (1e12, 12.)); B_ = 4.5       # working width by field size; least width of a grass strip
@nb.njit(cache=True)
def pieces(J, U, h, lmin):
    """connected pieces of equal pass number (8 neighbours): number of pieces worked, length travelled (extent of the coordinate along the pass), pieces shorter than 50 m"""
    H, W = J.shape; seen = np.zeros((H, W), nb.boolean); st = np.empty(H * W, np.int64); n = 0; L = 0.; sh = 0
    for a in range(H * W):
        i0, j0 = a // W, a % W
        if seen[i0, j0] or J[i0, j0] < 0: continue
        lo, hi = 1e18, -1e18; v = J[i0, j0]; k = 1; st[0] = a; seen[i0, j0] = True
        while k > 0:
            k -= 1; b = st[k]; i, j = b // W, b % W; x = U[i, j]
            if x < lo: lo = x
            if x > hi: hi = x
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    p, q = i + di, j + dj
                    if 0 <= p < H and 0 <= q < W and not seen[p, q] and J[p, q] == v: seen[p, q] = True; st[k] = p * W + q; k += 1
        l = hi - lo + h
        if l < lmin: continue
        n += 1; L += l
        if l < 50: sh += 1
    return n, L, sh
def densify(l, step, poly):
    if len(l) > 3 and np.hypot(*(l[0] - l[-1])) < 1e-6:                                              # closed line: let it start outside the field where it can
        out = np.flatnonzero(~shapely.contains_xy(poly, l[:-1, 0], l[:-1, 1]))
        if len(out): l = np.vstack([np.roll(l[:-1], -out[0], 0), l[out[0]]])
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(l, axis=0).T))]
    if d[-1] < step: return None
    s = np.arange(0, d[-1], step); p = np.column_stack([np.interp(s, d, l[:, 0]), np.interp(s, d, l[:, 1])]); k = max(int(6 / step), 1); q = np.pad(p, ((k, k), (0, 0)), mode='edge'); t = q[2 * k:] - q[:-2 * k]; az = np.unwrap(np.arctan2(t[:, 1], t[:, 0])); return p, az, np.r_[np.abs(np.diff(az)), 0] / step, s, az - az[0]
def field(ring, lon0, lat0, area, wmul=1.):
    kx, ky = 111320. * math.cos(math.radians(lat0)), 110574.; X, Y = (ring[:, 0] - lon0) * kx, (ring[:, 1] - lat0) * ky; w = next(b for a, b in WC if area < a) * wmul; h = w / 4; x0, y1 = X.min() - h, Y.max() + h; W, H = int((X.max() - x0) / h) + 2, int((y1 - Y.min()) / h) + 2
    if W * H > 3e6 or W < 4 or H < 4: return None
    m = np.zeros((H, W), 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - x0) / h - .5, (y1 - Y) / h - .5]) * 16).astype('i4')], 1, shift=4); m = m > 0
    if m.sum() < 30: return None
    ii, jj = np.nonzero(m); cx, cy = x0 + (jj + .5) * h, y1 - (ii + .5) * h                          # cell centres, metres
    r = grads(int(math.floor(lat0)), int(math.floor(lon0)))
    if r is None: return None
    (Hh, Ww), T, (dx, dy, G) = r; zs = G[0]; pad = 90.; gc = 10.; gx = np.arange(X.min() - pad, X.max() + pad + gc, gc); gy = np.arange(Y.min() - pad, Y.max() + pad + gc, gc); LO, LA = np.meshgrid(lon0 + gx / kx, lat0 + gy / ky); mr, mc = ((LA - T.f) / T.e - .5).astype('f4'), ((LO - T.c) / T.a - .5).astype('f4'); r0, c0 = int(max(mr.min() - 4, 0)), int(max(mc.min() - 4, 0)); zz = zs[r0:int(mr.max()) + 6, c0:int(mc.max()) + 6]; base = float(zz.mean()); Z = cv2.remap(zz - base, mc - c0, mr - r0, cv2.INTER_CUBIC, borderMode=cv2.BORDER_REPLICATE)
    u1 = lambda v: np.pad(v.astype('f4'), (0, -len(v) % 1000)).reshape(-1, 1000); q = lambda A: cv2.remap(A, u1((cx - gx[0]) / gc), u1((cy - gy[0]) / gc), cv2.INTER_LINEAR).ravel()[:len(cx)]; gX, gY = np.gradient(Z, gc, axis=1), np.gradient(Z, gc, axis=0); a, b, z = q(gX.astype('f4')), q(gY.astype('f4')), q(Z); s = np.hypot(a, b) * 100; con = np.arctan2(b, a) + np.pi / 2       # direction of the contour, mathematical angle
    Po = np.interp(s, PX, PY); M = mexp(s); lc = np.interp(s, LX, LY); mdn = math.atan2(-(s * np.sin(con - np.pi / 2)).mean(), -(s * np.cos(con - np.pi / 2)).mean()); u = X * math.cos(mdn + np.pi / 2) + Y * math.sin(mdn + np.pi / 2); lam = min(max(area / max(u.max() - u.min(), 1.), 5.), 122.); We = sfac(s) * (lam / 22.13) ** M; We = We / We.sum(); f = {k: np.minimum(1, lc / min(lam * k, 122. * max(k, 1))) ** (M + 1) for k in (.5, 1., 2.)}
    o = dict(w=w, cells=len(ii), s=float(s.mean()), lam=lam, pc=float((We * Po).sum()), pc1={k: float((We * (1 - (1 - Po) * f[k])).sum()) for k in f}); P0, P1, Ls, Ns, Sh = np.zeros(36), {k: np.zeros(36) for k in f}, np.zeros(36), np.zeros(36, int), np.zeros(36, int); J, Q = np.full((H, W), -1, 'i4'), np.zeros((H, W), 'f8')
    for d in range(36):                                                                                 # azimuth 5 d degrees from north
        t = math.pi / 2 - math.radians(5 * d); g = np.sqrt(np.abs(np.sin(t - con))); p = Po + (1 - Po) * g; P0[d] = (We * p).sum()
        for k in f: P1[k][d] = (We * (1 - (1 - p) * f[k])).sum()
        c = -cx * math.sin(t) + cy * math.cos(t); cv = -X * math.sin(t) + Y * math.cos(t); c = c - cv.min(); J[ii, jj] = np.maximum(c // w, 0); Q[ii, jj] = cx * math.cos(t) + cy * math.sin(t); Ns[d], Ls[d], Sh[d] = pieces(J, Q, h, w)
    o.update(P0=P0.astype('f4'), P1={k: v.astype('f4') for k, v in P1.items()}, L=Ls.astype('f4'), N=Ns, short=Sh)
    poly = shapely.polygons(np.column_stack([X, Y])); poly = poly if poly.is_valid else poly.buffer(0); cg = contourpy.contour_generator(gx, gy, Z)
    def lines(lev):
        S = [densify(l, 2., poly) for l in cg.lines(lev) if len(l) > 2]; S = [x for x in S if x is not None and shapely.contains_xy(poly, x[0][:, 0], x[0][:, 1]).any()]
        return None if not S else tuple(np.concatenate([x[k] for x in S]) for k in range(5)) + (np.repeat(np.arange(len(S)), [len(x[0]) for x in S]),)
    def lay(levels, strip):
        """passes parallel to the guide line above; returns pass numbers, angle to the contour, and what is grass"""
        n = len(ii); dist = np.full(n, np.nan); az = np.zeros(n); cu = np.zeros(n); lab = np.zeros(n, int); up = np.zeros(n, bool); sg = np.zeros(n, int); al, tu, lf = np.zeros(n), np.zeros(n), np.zeros(n); lv = np.asarray(levels); k = np.clip((z[:, None] <= lv[None]).sum(1) - 1, 0, len(lv) - 1)      # levels run downhill; the last one at or above the cell
        for e in range(len(lv)):
            u_ = k == e
            if not u_.any(): continue
            S = lines(lv[e])
            if S is None: return None
            dd, ix = cKDTree(S[0]).query(np.column_stack([cx[u_], cy[u_]])); dist[u_] = dd; az[u_] = S[1][ix]; cu[u_] = S[2][ix]; lab[u_] = e; up[u_] = z[u_] > lv[e]; al[u_] = S[3][ix]; tu[u_] = S[4][ix]; sg[u_] = S[5][ix]; v_ = np.column_stack([cx[u_], cy[u_]]) - S[0][ix]; lf[u_] = np.where(np.cos(S[1][ix]) * v_[:, 1] - np.sin(S[1][ix]) * v_[:, 0] >= 0, 1., -1.)      # lf: 1 left of the line, -1 right
        g = np.sqrt(np.abs(np.sin(az - con))); th = np.degrees(np.arcsin(np.clip(g ** 2, 0, 1)))
        if strip: gr = ~up & (dist < B_); c = np.where(up, dist, dist - B_); num = np.floor(c / w).astype(int); idx = (lab * 40 + sg % 40) * 4000 + num * 2 + up; mid = np.where(up, (num + .5) * w, B_ + (num + .5) * w) * lf
        else: gr = np.zeros(n, bool); c = np.where(up, dist, -dist) + w / 2; num = np.floor(c / w).astype(int); idx = 2000 + num + 4000 * sg; mid = np.abs(num * w) * lf
        J[:] = -1; J[ii, jj] = np.where(gr, -1, idx); Q[ii, jj] = al - mid * tu; N_, L_, S_ = pieces(J, Q, h, w); return g, th, gr, N_, L_, S_, cu
    R = lay([float(np.median(z))], False)
    if R is not None: g, th, gr, N_, L_, S_, cu = R; p = Po + (1 - Po) * g; o['one'] = dict(P0=float((We * p).sum()), P1={k: float((We * (1 - (1 - p) * f[k])).sum()) for k in f}, N=N_, L=L_, short=S_, th=float(th.mean()), off15=float((th > 15).mean()), sharp=float((cu > 1 / 15).mean()))
    sm = float(s.mean()); lcm = float(np.interp(sm, LX, LY)); dz = lcm * sm / 100; zt, zb = np.percentile(z, [1, 99])[::-1]; lev = [zt - dz * k for k in range(1, 400) if zt - dz * k > zb + .15 * dz]
    if not lev: o['strips'] = None if R is None else {**{k: v for k, v in o['one'].items() if k != 'P1'}, 'grass': 0., 'n': 0}
    else:
        R = lay(lev, True)
        if R is not None: g, th, gr, N_, L_, S_, cu = R; c_ = ~gr; p = Po + (1 - Po) * g; o['strips'] = dict(P0=float((We * p)[c_].sum() / We[c_].sum()), N=N_, L=L_, short=S_, th=float(th[c_].mean()), off15=float((th[c_] > 15).mean()), sharp=float((cu[c_] > 1 / 15).mean()), grass=float(gr.mean()), n=len(lev))
    # length of the slope that water runs down inside the field: uphill distance along the steepest of eight neighbours, twice its mean
    st_ = max(int(round(max(h, 5.) / h)), 1); gi, gj = np.meshgrid(np.arange(0, H, st_), np.arange(0, W, st_), indexing='ij'); xf, yf = x0 + (gj + .5) * h, y1 - (gi + .5) * h; zg = cv2.remap(Z, ((xf - gx[0]) / gc).astype('f4'), ((yf - gy[0]) / gc).astype('f4'), cv2.INTER_LINEAR).astype('f8'); o['lam_flow'] = float(flow(zg, m[::st_, ::st_], h * st_)); return o
@nb.njit(cache=True)
def flow(z, m, h):
    """twice the mean distance uphill, along the steepest of eight neighbours, to the edge of the field or the top of the slope"""
    H, W = z.shape; v = z.ravel(); ix = np.argsort(-v); up = np.zeros(H * W); s = 0.; n = 0
    for a in ix:
        i, j = a // W, a % W
        if not m[i, j]: continue
        best = 0.; bp = -1; bd = 0.
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                p, q = i + di, j + dj
                if (di or dj) and 0 <= p < H and 0 <= q < W:
                    d = h * math.sqrt(di * di + dj * dj); g = (z[p, q] - z[i, j]) / d
                    if g > best: best = g; bp = p * W + q; bd = d
        if bp >= 0 and m[bp // W, bp % W]: up[a] = up[bp] + bd
        s += up[a]; n += 1
    return 2 * (s / max(n, 1) + h / 2)
def group(a):
    z, g, q = a; t0 = time.time()                                                                     # q: rows of the base table with lon, lat, area
    for t_ in range(4):
        try: R, m, S = footer(z, 2025); t = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(int(g), columns=['geometry', 'metrics:area']); break
        except Exception: time.sleep(3); t = None
    if t is None: return [], z, g, -1
    ar = t.column('metrics:area').to_numpy(); lo, hi = q.area.min() * .98, q.area.max() * 1.02; k = np.flatnonzero((ar >= lo) & (ar <= hi)); from fieldgeom import geom; xy, rr = from_wkb(t.column('geometry').to_pandas().values[k]); o = geom(xy, rr, 0, len(rr) - 1); key = {(np.float32(a), np.float32(b)): i for i, (a, b) in enumerate(zip(o[:, 1], o[:, 2]))}; O = []
    for r in q.itertuples():
        i = key.get((np.float32(r.lon), np.float32(r.lat)))
        if i is None: O.append(dict(row=r.row, err='polygon')); continue
        for wm in (1., 2.):
            try: e = field(xy[rr[i]:rr[i + 1]], float(r.lon), float(r.lat), float(r.area), wm)
            except Exception: e = None; O.append(dict(row=r.row, wm=wm, err=traceback.format_exc()[-300:])); continue
            O.append(dict(row=r.row, wm=wm, **e) if e else dict(row=r.row, wm=wm, err='size'))
    return O, z, g, time.time() - t0
if __name__ == '__main__':
    NG, NF, nt = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); f = pd.read_parquet(f'{C}/turn_base.parquet', columns=['lon', 'lat', 'area', 's', 'wc', 'E1', 'az']); F2 = sorted(glob.glob(f'{C}/turn2025/*.npz')); n = [len(np.load(p)['lon']) for p in F2]; assert sum(n) == len(f); f['file'] = np.repeat(np.arange(len(F2)), n); f['row'] = np.arange(len(f)); use = f[((f.wc == 40) | (f.wc == 0)) & np.isfinite(f.E1) & np.isfinite(f.az) & (f.s >= 3) & (f.s < 40)]; c = use.groupby('file').size(); rng = np.random.default_rng(2027); pick = rng.choice(c.index[c >= 5], min(NG, (c >= 5).sum()), replace=False); J = []; Wt = {}
    for p in pick:
        q = use[use.file == p]; q = q.sample(min(NF, len(q)), random_state=int(p)); b = os.path.basename(F2[p])[1:-4].split('_'); J.append((int(b[0]), int(b[2]), q)); Wt.update({r: c[p] / len(q) for r in q.row})
    out = f'{C}/path.pkl'
    if len(sys.argv) > 4:                                                                             # only the fields that failed before
        bad = {x['row'] for x in pd.read_pickle(out)[0] if 'err' in x and x['err'] not in ('size', 'polygon')}; J = [(a, b, q[q.row.isin(bad)]) for a, b, q in J if q.row.isin(bad).any()]; out = f'{C}/path2.pkl'
    R = []; t0 = time.time()
    if os.path.exists(out + '.part'):
        R = pd.read_pickle(out + '.part')[0]; R = [x for x in R if 'err' not in x or x['err'] in ('size', 'polygon')]; ok = {x['row'] for x in R}; J = [(a, b, q[~q.row.isin(ok)]) for a, b, q in J if (~q.row.isin(ok)).any()]
    print('row groups', len(J), 'fields', sum(len(x[2]) for x in J), 'already', len({x['row'] for x in R}), flush=True)
    with mp.get_context('spawn').Pool(nt, maxtasksperchild=25) as pool:
        for k, (o, z, g, s) in enumerate(pool.imap_unordered(group, J)):
            R += o
            if k % 10 == 9: print(k + 1, len(J), 'results', len(R), 'errors', sum('err' in x for x in R), round(time.time() - t0), flush=True); pd.to_pickle((R, Wt), out + '.part')
    pd.to_pickle((R, Wt), out); er = pd.Series([x['err'] for x in R if 'err' in x], dtype=object); print('done', len(R), er.value_counts().head(5).to_dict(), round(time.time() - t0), flush=True)
