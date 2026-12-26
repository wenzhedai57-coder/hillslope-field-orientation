
# The global field map against official parcel maps, in cells of 0.1 degree, and by field size and slope
import sys; sys.path.insert(0, '.'); from agglib import *; from ana import prep; import pickle, time, warnings; warnings.filterwarnings('ignore')
NM = dict(fr='France', at='Austria', cz='Czechia', sk='Slovakia', hr='Croatia', si='Slovenia', it_1='Italy (part)', de_th='Thuringia', de_by='Bavaria', de_he='Hesse', de_sax='Saxony', de_bw='Baden-Württ.', pt='Portugal', es='Spain (part)', bg='Bulgaria', pl='Poland', be_wal='Wallonia', lt='Lithuania', lv='Latvia', ee='Estonia', jp='Japan', ec_ro='Romania'); K = lambda lo, la: (np.floor((np.asarray(la, float) + 90) * 10).astype('i8') * 3600 + np.floor((np.asarray(lo, float) + 180) * 10).astype('i8'))
O = {}; keep = set()
for c in NM:
    p = CACHE / f'official/{c}.parquet'
    if not p.exists(): continue
    d = pd.read_parquet(p); a = 'A' if (d.use == 'A').mean() > .02 else 'U'; d = d[(d.s >= 3) & (d.s < 40) & (d.el >= 1.5) & (d.use == a) & (d.area >= 2000)]; th = 90 - np.abs(((d.az - d.dn + 90) % 180) - 90); card = lambda x: (np.minimum(x % 90, 90 - x % 90) < 5) * 1.; d = d.assign(A=np.cos(2 * np.radians(th)), k=K(d.lon, d.lat), q=card(d.az), qe=card(d.dir)); O[c] = d.groupby('k').agg(n=('A', 'size'), A=('A', 'mean'), ha=('area', 'median'), q=('q', 'mean'), qe=('qe', 'mean')); keep |= set(O[c].index); print(c, len(d), len(O[c]), flush=True)
keep = np.array(sorted(keep)); acc = []; t0 = time.time()
for f in sorted(glob.glob(str(CACHE / 'census2025/*.npy'))):
    E, W = load(f, smin=3)
    if len(E) == 0: continue
    k = K(E['lon'], E['lat']); m = np.isin(k, keep)
    if not m.any(): continue
    E, W, k = E[m], W[m], k[m]; s, th, A, el, ar = cols(E); q = (s < 40) & (el >= 1.5) & ((W == 40) | (W == 0)) & (ar >= 2000)
    if q.any(): acc.append(pd.DataFrame(dict(k=k[q], A=A[q].astype('f4'), ar=ar[q].astype('f4'), q=card(E['az'][q] / 100.).astype('f4'), qe=card(E['dir'][q] / 100.).astype('f4'))))
M = pd.concat(acc, ignore_index=True); M = M.groupby('k').agg(n=('A', 'size'), A=('A', 'mean'), ha=('ar', 'median'), q=('q', 'mean'), qe=('qe', 'mean')); R = {}
for c, o in O.items():
    j = o.join(M, lsuffix='_o', rsuffix='_m', how='inner'); j = j[(j.n_o >= 30) & (j.n_m >= 30)]
    if len(j) < 5: continue
    w = np.minimum(j.n_o, j.n_m); ma, mb = np.average(j.A_o, weights=w), np.average(j.A_m, weights=w); rw = np.average((j.A_o - ma) * (j.A_m - mb), weights=w) / np.sqrt(np.average((j.A_o - ma) ** 2, weights=w) * np.average((j.A_m - mb) ** 2, weights=w)); R[c] = dict(name=NM[c], cells=len(j), r=float(np.corrcoef(j.A_o, j.A_m)[0, 1]), rw=float(rw), A_o=float(ma), A_m=float(mb), n_o=int(j.n_o.sum()), n_m=int(j.n_m.sum()), ha_o=float(np.average(j.ha_o, weights=w) / 1e4), ha_m=float(np.average(j.ha_m, weights=w) / 1e4), compass=[float(np.average(j[x], weights=w)) for x in ('q_o', 'qe_o', 'q_m', 'qe_m')], d=j)
J = pd.concat([v['d'] for c, v in R.items() if c != 'ec_ro']); R['pool'] = dict(r=float(np.corrcoef(J.A_o, J.A_m)[0, 1]), cells=len(J), slope=float(np.polyfit(J.A_o, J.A_m, 1)[0])); pickle.dump(R, open(CACHE / 'fin_valid.pkl', 'wb')); print('seconds', round(time.time() - t0)); [print(c, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items() if k != 'd'}) for c, v in R.items()]
