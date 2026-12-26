
# Roads around every field whose rows were read from photographs, measured from the edge of the polygon
import sys; sys.path.insert(0, '.'); from roadlib import *; import shapely, glob, os, traceback, warnings, multiprocessing as mp; warnings.filterwarnings('ignore'); NEAR = 30.
COL = ['raz', 'gap', 'rc', 'paz', 'pgap', 'L', 'C2', 'S2', 'C4', 'S4', 'Lp', 'C2p', 'S2p', 'C4p', 'S4p']
def around(lon, lat, P0):
    N = len(lon); out = np.full((N, 15), np.nan, 'f4'); c = np.floor(np.column_stack([lon, lat]) / .5).astype(int)
    for cell in np.unique(c, axis=0):
        m_ = np.flatnonzero((c == cell).all(1)); x, y = lon[m_].astype(float), lat[m_].astype(float); pad = .014; cs = max(np.cos(np.radians(np.abs(y).max())), .2); RD = roads(x.min() - pad / cs, y.min() - pad, x.max() + pad / cs, y.max() + pad)
        if RD is None or len(RD) == 0: continue
        la0, lo0 = y.mean(), x.mean(); kx = 111320 * np.cos(np.radians(la0)); ky = 110574.; X = (RD[:, [0, 2]] - lo0) * kx; Y = (RD[:, [1, 3]] - la0) * ky; dx, dy = X[:, 1] - X[:, 0], Y[:, 1] - Y[:, 0]; L = np.hypot(dx, dy); n = np.maximum(1, np.ceil(L / 20.).astype(int)); ii = np.repeat(np.arange(len(L)), n); f = np.arange(len(ii)) - np.repeat(np.r_[0, np.cumsum(n)[:-1]], n); f0, f1 = f / n[ii], (f + 1) / n[ii]
        P = np.stack([np.column_stack([X[ii, 0] + dx[ii] * f0, Y[ii, 0] + dy[ii] * f0]), np.column_stack([X[ii, 0] + dx[ii] * f1, Y[ii, 0] + dy[ii] * f1])], 1); az = np.degrees(np.arctan2(dx, dy))[ii] % 180; ln = (L / n)[ii]; cl = RD[ii, 4]; keep = ln > .05; P, az, ln, cl = P[keep], az[keep], ln[keep], cl[keep]; G = shapely.linestrings(P)
        pol = shapely.transform(P0[m_], lambda q: np.column_stack([(q[:, 0] - lo0) * kx, (q[:, 1] - la0) * ky])); bad = ~shapely.is_valid(pol); pol[bad] = shapely.buffer(pol[bad], 0)
        for col, kp in ((0, np.ones(len(G), bool)), (1, cl == 1)):
            if not kp.any(): continue
            Gs, a_, l_, c_ = G[kp], az[kp], ln[kp], cl[kp]; tr = shapely.STRtree(Gs); a, b2 = tr.query_nearest(pol, max_distance=1000., all_matches=False); D = shapely.distance(pol[a], Gs[b2])
            if col == 0: out[m_[a], 0], out[m_[a], 1], out[m_[a], 2] = a_[b2], D, c_[b2]
            else: out[m_[a], 3], out[m_[a], 4] = a_[b2], D
            a, b2 = tr.query(pol, predicate='dwithin', distance=NEAR); r = np.radians(a_[b2]); V = [np.bincount(a, l_[b2] * v, minlength=len(m_)) for v in (np.ones(len(a)), np.cos(2 * r), np.sin(2 * r), np.cos(4 * r), np.sin(4 * r))]; out[m_, 5 + 5 * col:10 + 5 * col] = np.column_stack(V)
    return out
def go(p):
    q = p.replace('.pkl', '_road2.pkl')
    if os.path.exists(q): return
    t = time.time()
    try: d = pd.read_pickle(p); r = around(d.lon.values, d.lat.values, np.array(list(d.ll), dtype=object)); pd.DataFrame(r, columns=COL, index=d.index).to_pickle(q); print(os.path.basename(p), len(d), round(float(np.isfinite(r[:, 0]).mean()), 2), round(time.time() - t), flush=True)
    except Exception: print(p, 'ERR', traceback.format_exc()[-400:], flush=True); raise
if __name__ == '__main__':
    F = [str(CACHE / f'{a}/{b}.pkl') for a, b in [('rowdir', c) for c in 'us_rows cz at hr de_th de_by de_he de_bw de_sax it_1 pt es be_wal si fr jp'.split()] + [('rowmax', c) for c in ('Brazil-Flooding-May24', 'Kahramanmaras-turkey-earthquake-23', 'Morocco-Earthquake-Sept-2023', 'southafrica-flooding22')]]
    with mp.get_context('spawn').Pool(int(sys.argv[1])) as pool: [None for _ in pool.imap_unordered(go, F)]
    print('done', flush=True)
