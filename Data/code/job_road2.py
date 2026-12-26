
# Roads around every sampled hillslope field, measured from the edge of the polygon: nearest road, and the direction of all road pieces within 30 m
import sys; sys.path.insert(0, '.'); from roadlib import *; from censuslib import footer, from_wkb, geom; import shapely, glob, os, traceback, warnings, multiprocessing as mp; warnings.filterwarnings('ignore')
IN = CACHE / 'turn2025'; OUT = CACHE / 'road2b'; os.makedirs(OUT, exist_ok=True); NEAR = 30.
key = lambda lo, la: (np.asarray(lo).astype('f4').view('i4').astype('i8') << 32) ^ (np.asarray(la).astype('f4').view('i4').astype('i8') & 0xffffffff)
def block(b):
    q = OUT / (b + '.npy')
    if q.exists(): return
    t = time.time()
    try:
        z, k, g = int(b[1:3]), int(b[4:8]), int(b.split('_')[2]); d = np.load(IN / (b + '.npz')); lon, lat = d['lon'], d['lat']; N = len(lon); out = np.full((N, 15), np.nan, 'f4')
        for a in range(4):
            try: R, m, S = footer(z, 2025); T = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(g, columns=['geometry', 'metrics:area']); break
            except Exception: time.sleep(2)
        ar = T.column('metrics:area').to_numpy(); xy, rr = from_wkb(T.column('geometry').to_pandas().values[ar >= 2000.]); o = geom(xy, rr, 0, len(rr) - 1); kk = key(o[:, 1], o[:, 2]); s = np.argsort(kk); q0 = key(lon, lat); j = np.minimum(np.searchsorted(kk[s], q0), len(s) - 1); hit = kk[s][j] == q0; ix = s[j]; c = np.floor(np.column_stack([lon, lat]) / .5).astype(int)
        for cell in np.unique(c, axis=0):
            m_ = np.flatnonzero((c == cell).all(1) & hit)
            if len(m_) == 0: continue
            x, y = lon[m_].astype(float), lat[m_].astype(float); pad = .014; cs = max(np.cos(np.radians(np.abs(y).max())), .2); RD = roads(x.min() - pad / cs, y.min() - pad, x.max() + pad / cs, y.max() + pad)
            if RD is None or len(RD) == 0: continue
            la0, lo0 = y.mean(), x.mean(); kx = 111320 * np.cos(np.radians(la0)); ky = 110574.; X = (RD[:, [0, 2]] - lo0) * kx; Y = (RD[:, [1, 3]] - la0) * ky; dx, dy = X[:, 1] - X[:, 0], Y[:, 1] - Y[:, 0]; L = np.hypot(dx, dy); n = np.maximum(1, np.ceil(L / 20.).astype(int)); ii = np.repeat(np.arange(len(L)), n); f = np.arange(len(ii)) - np.repeat(np.r_[0, np.cumsum(n)[:-1]], n); f0, f1 = f / n[ii], (f + 1) / n[ii]
            P = np.stack([np.column_stack([X[ii, 0] + dx[ii] * f0, Y[ii, 0] + dy[ii] * f0]), np.column_stack([X[ii, 0] + dx[ii] * f1, Y[ii, 0] + dy[ii] * f1])], 1); az = np.degrees(np.arctan2(dx, dy))[ii] % 180; ln = (L / n)[ii]; cl = RD[ii, 4]; keep = ln > .05; P, az, ln, cl = P[keep], az[keep], ln[keep], cl[keep]; G = shapely.linestrings(P)
            le = (rr[1:] - rr[:-1])[ix[m_]]; cc = np.concatenate([xy[rr[i]:rr[i + 1]] for i in ix[m_]]); W = np.column_stack([(cc[:, 0] - lo0) * kx, (cc[:, 1] - la0) * ky]); pol = shapely.polygons(shapely.linearrings(W, indices=np.repeat(np.arange(len(m_)), le))); bad = ~shapely.is_valid(pol); pol[bad] = shapely.buffer(pol[bad], 0)
            for col, kp in ((0, np.ones(len(G), bool)), (1, cl == 1)):
                if not kp.any(): continue
                Gs, a_, l_, c_ = G[kp], az[kp], ln[kp], cl[kp]; tr = shapely.STRtree(Gs); a, b2 = tr.query_nearest(pol, max_distance=1000., all_matches=False); D = shapely.distance(pol[a], Gs[b2])
                if col == 0: out[m_[a], 0], out[m_[a], 1], out[m_[a], 2] = a_[b2], D, c_[b2]
                else: out[m_[a], 3], out[m_[a], 4] = a_[b2], D
                a, b2 = tr.query(pol, predicate='dwithin', distance=NEAR); r = np.radians(a_[b2]); V = [np.bincount(a, l_[b2] * v, minlength=len(m_)) for v in (np.ones(len(a)), np.cos(2 * r), np.sin(2 * r), np.cos(4 * r), np.sin(4 * r))]; out[m_, 5 + 5 * col:10 + 5 * col] = np.column_stack(V)
        np.save(q, out); open(CACHE / 'road2b.log', 'a').write(f"{b} {N} {hit.mean():.3f} {np.isfinite(out[:, 0]).mean():.2f} {time.time() - t:.0f}\n")
    except Exception: open(CACHE / 'road2b.log', 'a').write(f"{b} ERR {traceback.format_exc()[-400:]!r}\n"); raise
if __name__ == '__main__':
    B = [os.path.basename(p)[:-4] for p in sorted(glob.glob(str(IN / '*.npz')))]; np.random.default_rng(5).shuffle(B); B = [b for b in B if not (OUT / (b + '.npy')).exists()]; print(len(B), 'blocks left', flush=True)
    with mp.get_context('spawn').Pool(int(sys.argv[1]), maxtasksperchild=60) as p: [None for _ in p.imap_unordered(block, B)]
    print('done', flush=True)
