
# One pass over the whole census: world, region, country, slope and size tables, angle histogram, maps and robustness variants
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle, time
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); NC = len(ci) + 1; AB = np.array([0.2, .5, 1, 2, 5, 10, 20, 50, 1e9]) * 1e4; SV = np.array([3, 5, 8, 12, 16, 20, 30, 40.001])
CONT = np.r_[['none'], ci.CONTINENT.values]; CC, CU = pd.factorize(CONT)
VAR = ['main', 'el1.2', 'el2', 'ha0.5', 'ha1', 'score30', 'score50', 'slope5', 'nomask', 'dem45sub', 'dem90', 'edges']
t0 = time.time(); F = sorted(glob.glob(str(CACHE / 'census2025/*.npy'))); tot = np.zeros(8); T = np.zeros((NC, len(SV) - 1, len(AB) - 1, 8)); H = np.zeros((NC, 90, 2)); G = np.zeros((720, 1440, 6)); cell = {}; V = np.zeros((len(VAR), len(CU), 7)); allT = np.zeros((NC, 4)); SL = np.zeros((11, 6)); wcdone = 0; ncl = {v: {} for v in range(len(VAR))}
def add(D, k, v):
    for a, b in zip(k.tolist(), v): D[a] = D.get(a, 0) + b
for i, p in enumerate(F):
    E = np.load(p); q = CACHE / 'census2025_wc' / os.path.basename(p); W = np.load(q) if q.exists() else np.zeros(len(E), 'u1'); wcdone += q.exists()
    if len(E) == 0: continue
    ok = E['s45'] < 65000; tot[0] += len(E); tot[1] += E['area'].sum(dtype='f8'); E, W = E[ok], W[ok]; s, th, A, el, ar = cols(E); c = country(E['lon'], E['lat']).astype('i8'); c = np.where(c < NC, c, 0); tot[2] += len(E); tot[3] += ar.sum()
    crop = (W == 40) | (W == 0); sc = E['score']; b = np.digitize(s, [0, 1, 2, 3, 5, 8, 12, 16, 20, 30, 40, 1e9]) - 1; cr2 = crop | (s < 2)
    for j, v in enumerate((np.ones(len(s)), ar)): SL[:, j] += np.bincount(b[cr2], v[cr2], minlength=11)
    e15 = cr2 & (el >= 1.5)
    for j, v in enumerate((np.ones(len(s)), ar, A * ar, A)): SL[:, 2 + j] += np.bincount(b[e15], v[e15], minlength=11)
    hs = (s >= 3) & (s < 40); k = hs & crop
    for j, v in enumerate((np.ones(len(s)), ar)): allT[:, j] += np.bincount(c[k], v[k], minlength=NC)
    m = k & (el >= 1.5); cm, sm, am = c[m], np.clip(np.digitize(s[m], SV) - 1, 0, len(SV) - 2), np.clip(np.digitize(ar[m], AB) - 1, 0, len(AB) - 2); ix = (cm * (len(SV) - 1) + sm) * (len(AB) - 1) + am; Am, arm, thm = A[m], ar[m], th[m]
    for j, v in enumerate((np.ones(m.sum()), arm, Am, Am * arm, (thm < 30) * 1., (thm < 30) * arm, (thm > 60) * 1., (thm > 60) * arm)): T[..., j] += np.bincount(ix, v, minlength=T[..., 0].size).reshape(T.shape[:3])
    t2 = np.minimum(thm.astype(int), 89); H[..., 0] += np.bincount(cm * 90 + t2, minlength=NC * 90).reshape(NC, 90); H[..., 1] += np.bincount(cm * 90 + t2, arm, minlength=NC * 90).reshape(NC, 90)
    lo, la = E['lon'][m], E['lat'][m]; gi = ((90 - la) / .25).astype(int).clip(0, 719) * 1440 + ((lo + 180) / .25).astype(int).clip(0, 1439)
    for j, v in enumerate((np.ones(m.sum()), arm, Am, Am * arm, (thm < 30) * arm, (thm > 60) * arm)): G[..., j] += np.bincount(gi, v, minlength=720 * 1440).reshape(720, 1440)
    sel = [m, k & (el >= 1.2), k & (el >= 2), m & (ar >= 5000), m & (ar >= 1e4), m & (sc >= 30), m & (sc >= 50), m & (s >= 5), hs & (el >= 1.5)]; s9 = E['s90'] / 100.; g9 = E['s90'] < 65000; A9 = np.cos(2 * np.radians(np.abs(((E['az'] / 100. - E['d90'] / 100.) % 180) - 90))); h9 = g9 & (s9 >= 3) & (s9 < 40) & crop & (el >= 1.5); sel += [m & g9, h9, m]; AE = np.cos(2 * np.radians(np.abs(((E['dir'] / 100. - E['d45'] / 100.) % 180) - 90)))
    key = (np.floor(E['lat']).astype('i8') + 90) * 360 + np.floor(E['lon']).astype('i8') + 180; cq = CC[c]
    for v, q_ in enumerate(sel):
        if not q_.any(): continue
        a_ = (A9 if v == 10 else AE if v == 11 else A)[q_]; r_ = ar[q_]; g_ = cq[q_]
        for j, x in enumerate((np.ones(len(a_)), r_, a_, a_ * r_)): V[v, :, j] += np.bincount(g_, x, minlength=len(CU))
        kk, inv = np.unique(key[q_], return_inverse=True); add(ncl[v], kk, np.column_stack([np.bincount(inv, r_), np.bincount(inv, a_ * r_), np.bincount(inv), np.bincount(inv, a_)]))
    if i % 100 == 0: print(i, len(F), round(time.time() - t0), flush=True)
def clus(D):
    M = np.array(list(D.values())); W_, Y, n, y = M.T; mu = Y.sum() / W_.sum(); se = np.sqrt(((Y - mu * W_) ** 2).sum()) / W_.sum(); m0 = y.sum() / n.sum(); s0 = np.sqrt(((y - m0 * n) ** 2).sum()) / n.sum(); return mu, se, m0, s0, int(n.sum()), W_.sum(), len(M)
out = dict(F=len(F), wc=wcdone, tot=tot, T=T, H=H, G=G, V=V, VAR=VAR, CU=CU, allT=allT, SL=SL, SV=SV, AB=AB, iso=np.r_[['none'], ci.ADM0_A3.values], name=np.r_[['none'], ci.NAME_LONG.values], cont=CONT, var={VAR[v]: clus(ncl[v]) for v in range(len(VAR)) if ncl[v]})
pickle.dump(out, open(CACHE / 'fin_census.pkl', 'wb')); print('done', round(time.time() - t0)); [print(k, np.round(v, 4)) for k, v in out['var'].items()]
