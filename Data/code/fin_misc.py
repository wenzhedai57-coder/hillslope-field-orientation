
# Row detector against the French register, rows against long sides, and a second elevation model against the global one
import sys; sys.path.insert(0, '.'); from ana import *; import pickle, gc, warnings; warnings.filterwarnings('ignore'); M = {}
NM = dict(cz='Czechia', at='Austria', hr='Croatia', de_th='Thuringia', de_by='Bavaria', de_he='Hesse', de_bw='Baden-Württ.', de_sax='Saxony', it_1='Italy (north)', pt='Portugal', es='Spain', be_wal='Wallonia', jp='Japan', si='Slovenia', fr='France', us_rows='United States'); MX = {'Kahramanmaras-turkey-earthquake-23': 'Türkiye', 'Morocco-Earthquake-Sept-2023': 'Morocco', 'Brazil-Flooding-May24': 'Brazil (south)', 'southafrica-flooding22': 'South Africa'}
# detector against the register of rows measured in French parcels
c = pd.read_pickle(CACHE / 'cal_fr_out.pkl'); c['e'] = ang(c.r, c.rowt); k = c.peak > .5; M['cal'] = dict(n=len(c), kept=float(k.mean()), nk=int(k.sum()), hist=np.histogram(c.e[k], np.arange(0, 91, 5))[0], within={x: float((c.e[k] < x).mean()) for x in (5, 10, 15, 30)}, A_register=float(-np.cos(2 * np.radians(c.rowt[k] - c.dn[k])).mean()), A_found=float(-np.cos(2 * np.radians(c.r[k] - c.dn[k])).mean())); print('calibration', M['cal'])
O = []; T = []
for fo, m in (('rowdir', NM), ('rowmax', MX)):
    for p, nm in m.items():
        f = CACHE / f'{fo}/{p}.pkl'
        if not f.exists(): continue
        d = rd(p, folder=fo)
        if len(d) < 100 or 'off' not in d: print('left out', p, len(d)); continue
        O.append(d[['el', 'off', 'Ar', 'As', 's', 'area', 'thr', 'ths']].assign(place=p)); T.append(rowsum(d, nm) | dict(across30=round(float((d[d.el >= 1.5].off > 60).mean()), 3)))
R = pd.concat(O, ignore_index=True); R['eb'] = pd.cut(R.el, [1, 1.25, 1.5, 2, 3, 5, 1000]); g = R.groupby(['place', 'eb'], observed=True).off.agg(n='size', al=lambda x: (x < 15).mean(), ac=lambda x: (x > 75).mean()).reset_index(); g = g[g.n >= 20]; pr = g.groupby('eb', observed=True)[['al', 'ac']].mean(); pickle.dump(pr, open(CACHE / 'row_probs.pkl', 'wb')); M['row_probs'] = pr; M['rows'] = pd.DataFrame(T); e = R[R.el >= 1.5]; M['rows_all'] = dict(n=len(e), nall=len(R), A_rows=float(e.Ar.mean()), A_side=float(e.As.mean()), r_place=float(np.corrcoef(M['rows'].A_rows, M['rows'].A_side)[0, 1])); print(M['rows'].to_string()); print(M['rows_all']); print(pr.round(3).to_string())
# register: rows against the long side of French parcels
V = pd.read_pickle(CACHE / 'val_france.pkl'); a = ang(V.rowt, V.az); k = (V.el >= 1.5) & V.rowt.notna(); M['register'] = dict(n=int(len(V)), n_el=int(k.sum()), within15=float((a[k] < 15).mean()), within30=float((a[k] < 30).mean()), across=float((a[k] > 75).mean())); print('register', M['register']); del V, R
# terrain: 10-m lidar model against the global model, United States
D = pd.read_parquet(CACHE / 'dem3.parquet').reset_index(drop=True); D['dir'] = np.nan
for b, q in D.groupby('f'): D.loc[q.index, 'dir'] = axis(b, q.lon.values, q.lat.values)
D = D[(D.s3 >= 0) & (D.el >= 1.5) & np.isfinite(D.dir)]; f3 = lambda x: float(np.cos(4 * np.radians(x)).mean()); f1 = lambda x: float(np.cos(2 * np.radians(x)).mean()); G = [(lo, hi, len(a_), f3(90 - ang(a_.dir, a_.dc)), len(b_), f3(90 - ang(b_.dir, b_.d3))) for lo, hi in ((3, 5), (5, 8), (8, 12), (12, 20), (20, 40)) for a_, b_ in [(D[(D.sc >= lo) & (D.sc < hi)], D[(D.s3 >= lo) & (D.s3 < hi)])]]; a_, b_ = D[(D.sc >= 3) & (D.sc < 40)], D[(D.s3 >= 3) & (D.s3 < 40)]; M['lidar'] = dict(n=len(D), blocks=int(D.f.nunique()), bins=G, glo=(f3(90 - ang(a_.dir, a_.dc)), f1(90 - ang(a_.dir, a_.dc)), len(a_)), lidar=(f3(90 - ang(b_.dir, b_.d3)), f1(90 - ang(b_.dir, b_.d3)), len(b_)), dirdiff=float(np.median(ang(a_.dc, a_.d3))), att=f3((a_.dc.values - a_.d3.values)[np.isfinite(a_.d3.values)]), far=float((np.abs((a_.dc - a_.d3 + 180) % 360 - 180) > 45).mean())); print('lidar', M['lidar']); del D
pickle.dump(M, open(CACHE / 'fin_misc.pkl', 'wb')); print('done')
