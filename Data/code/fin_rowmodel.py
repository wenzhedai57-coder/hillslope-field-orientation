
# Which way rows run in fields of a given shape: angle between rows and long axis, positive towards the contour, from photographs, by part of the world
import sys; sys.path.insert(0, '.'); from ana import *; import pickle
G = {'North America': [('rowdir', 'us_rows', 'el15'), ('rowdir', 'us_naip', 'compact')], 'South America': [('rowmax', 'Brazil-Flooding-May24', '')], 'Europe': [('rowdir', c, '') for c in 'cz at hr de_th de_by de_he de_bw de_sax it_1 pt es be_wal si fr'.split()], 'Other': [('rowdir', 'jp', ''), ('rowmax', 'Kahramanmaras-turkey-earthquake-23', ''), ('rowmax', 'Morocco-Earthquake-Sept-2023', ''), ('rowmax', 'southafrica-flooding22', '')]}
EB = np.array([1, 1.5, 2, 3, 1e9]); TB = np.array([0, 30, 60, 90.01]); rng = np.random.default_rng(11); NBT = 200; names = list(G); f = lambda x: 1 - np.sqrt(np.abs(np.sin(np.radians(x)))); H = {}; info = []
def table(d, w=None):
    """counts of the offset in 36 bins of 5 degrees, by elongation and by angle between long axis and contour"""
    e = np.clip(np.digitize(d.el, EB) - 1, 0, 3); D = ((d.dn.values + 90 - d.az.values + 90) % 180) - 90; s = np.where(D >= 0, 1, -1); t = np.clip(np.digitize(np.abs(D), TB) - 1, 0, 2); o = (((d.r.values - d.az.values + 90) % 180) - 90) * s; j = np.round(o / 5).astype(int) % 36; return np.bincount((e * 3 + t) * 36 + j, w, minlength=12 * 36).reshape(4, 3, 36)
D = {}
for g, L in G.items():
    for fo, c, kind in L:
        d = pd.read_pickle(CACHE / f'{fo}/{c}.pkl'); d = d[(d.peak > .5) & d.r.notna() & (d.s >= 3) & (d.s < 40)]; d = d[d.el >= 1.5] if kind == 'el15' else d[d.el < 1.5] if kind == 'compact' else d; d = d.reset_index(drop=True); cl = d.grp.values if 'grp' in d else (np.floor(d.lon * 5) * 10000 + np.floor(d.lat * 5)).values; D[(g, c)] = (d, pd.factorize(cl)[0]); info.append((g, c, len(d), int(pd.factorize(cl)[0].max() + 1)))
def model(boot=False):
    P = np.zeros((4, 4, 3, 36)); N = np.zeros((4, 4, 3)); A = np.zeros((4, 3, 36)); n_ = np.zeros((4, 3))
    for i, g in enumerate(names):
        k = np.zeros((4, 3))
        for (g2, c), (d, cl) in D.items():
            if g2 != g: continue
            w = None
            if boot: m = cl.max() + 1; w = np.bincount(rng.integers(0, m, m), minlength=m)[cl].astype(float)
            t = table(d, w); n = t.sum(-1); ok = n >= 15; P[i][ok] += (t / np.maximum(n, 1e-9)[..., None])[ok]; k += ok; N[i] += n
        P[i] = np.where((k > 0)[..., None], P[i] / np.maximum(k, 1)[..., None], np.nan)
    pool = np.nanmean(P, 0); use = (N >= 30) & np.isfinite(P).all(-1); P = np.where(use[..., None], P, pool[None]); return P / P.sum(-1, keepdims=True), N, use
P, N, use = model(); B = np.stack([model(True)[0] for _ in range(NBT)]); print(info); print('fields in each class', N.astype(int).tolist()); print('own photographs used', use.tolist())
# how much of the protection real rows keep, against this model and against rows along the long axis; one slope direction per field
PX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 28., 100.]); PY = np.array([1., .6, .5, .5, .6, .7, .8, .9, 1., 1.]); O = []
for (g, c), (d, cl) in D.items():
    q = 1 - np.interp(d.s, PX, PY); th = 90 - ang(d.r, d.dn); ax = 90 - ang(d.az, d.dn); gi = names.index(g); e = np.clip(np.digitize(d.el, EB) - 1, 0, 3); Dl = ((d.dn.values + 90 - d.az.values + 90) % 180) - 90; s = np.where(Dl >= 0, 1, -1); t = np.clip(np.digitize(np.abs(Dl), TB) - 1, 0, 2); az = d.az.values[:, None] + s[:, None] * 5 * np.arange(36)[None]; m = (P[gi, e, t] * f(90 - ang(az, d.dn.values[:, None]))).sum(1); O.append(dict(group=g, place=c, n=len(d), rows=float((q * f(th)).sum() / q.sum()), model=float((q * m).sum() / q.sum()), axis=float((q * f(ax)).sum() / q.sum())))
O = pd.DataFrame(O); print(O.round(3).to_string()); pickle.dump(dict(P=P, B=B, N=N, use=use, names=names, EB=EB, TB=TB, check=O), open(CACHE / 'row_dirs.pkl', 'wb')); print('done')
