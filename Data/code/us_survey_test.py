# Rows on the contour in surveyed and older American states, by the bearing of the slope; rows that curve along the contour are found by the automatic test alone
import sys; sys.path.insert(0, '.'); from ana import *; import pickle
F = pd.read_pickle(CACHE / 'rowdir/us_rows.pkl').drop(columns=['ll']); F['i'] = np.arange(len(F)); F['read'] = (F.peak > .5) & F.r.notna(); th = 90 - ang(F.r, F.dn); F['con'] = np.where(F.read, th < 15, 0) * 1.; F['down'] = np.where(F.read, th > 75, 0) * 1.; F['prot'] = np.where(F.read, 1 - np.sqrt(np.sin(np.radians(th))), 0.); F['asp'] = np.minimum(F.dn % 90, 90 - F.dn % 90); F['c3'] = np.digitize(F.asp, [15, 30]); F['c6'] = np.minimum((F.asp / 7.5).astype(int), 5); F['cd'] = np.where(F.read, np.minimum(F.r % 90, 90 - F.r % 90) < 5, 0) * 1.
Q = pd.read_pickle(CACHE / 'us_curve.pkl'); S = pd.read_pickle(CACHE / 'us_curve_smp.pkl'); Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz; b = Q.sort_values('key').groupby('n').tail(1).set_index('n'); b['i'] = S.i.loc[b.index].values; F = F.merge(b[['i', 'R1', 'R2', 'phi0']], on='i', how='left'); un = ~F.read; print('fields drawn', len(F), 'read', int(F.read.sum()), 'unread', int(un.sum()), 'of them tested for curved rows', int((un & F.R1.notna()).sum()))
rng = np.random.default_rng(5); bl = pd.factorize(F.grp)[0]; G = bl.max() + 1; W = rng.multinomial(G, np.ones(G) / G, size=2000).astype(float); R = dict(drawn=len(F), read=int(F.read.sum()), unread=int(un.sum()))
def rat(num, den, k): a, d = np.bincount(bl[k], num[k], minlength=G), np.bincount(bl[k], den[k], minlength=G); q = (W @ a) / np.maximum(W @ d, 1e-9); return (float(a.sum() / d.sum()), *np.percentile(q, [2.5, 97.5]).tolist(), int(den[k].sum()), q)
for lab, thr, off in (('main', .5, 15), ('loose', .4, 20), ('strict', .6, 10)):
    cu = (un & F.R1.notna() & (F.R2 > thr) & (F.R2 > F.R1) & (F.phi0.abs() < off)).values; den = (F.read.values | cu) * 1.; rd = F.read.values * 1.; O = {}
    for s in ('survey', 'metes'):
        m = (F.sys == s).values; O[s] = dict(all={k: rat(v, d, m) for k, v, d in (('con', F.con.values, rd), ('con_c', F.con.values + cu, den), ('prot', F.prot.values, rd), ('prot_c', F.prot.values + cu, den), ('compass', F.cd.values, rd), ('curved', cu * 1., np.ones(len(F))))}, c3=[{k: rat(v, d, m & (F.c3 == j).values) for k, v, d in (('con', F.con.values, rd), ('con_c', F.con.values + cu, den), ('down_c', F.down.values, den))} for j in range(3)], c6=[{k: rat(v, d, m & (F.c6 == j).values) for k, v, d in (('con', F.con.values, rd), ('con_c', F.con.values + cu, den))} for j in range(6)])
    for k in ('con', 'con_c'):
        a, b_ = [O[s]['c3'][0][k] for s in ('survey', 'metes')], [O[s]['c3'][2][k] for s in ('survey', 'metes')]; dd = [a[i][4] - b_[i][4] for i in (0, 1)]; O['contrast', k] = [(a[i][0] - b_[i][0], *np.percentile(dd[i], [2.5, 97.5]).tolist()) for i in (0, 1)] + [(a[0][0] - b_[0][0] - a[1][0] + b_[1][0], *np.percentile(dd[0] - dd[1], [2.5, 97.5]).tolist())]
    R[lab] = O
    for s in ('survey', 'metes'): print(lab, s, 'n', O[s]['all']['con'][3], O[s]['all']['con_c'][3], {k: np.round(v[:3], 3).tolist() for k, v in O[s]['all'].items()}); [print('    ', j, {k: np.round(v[:3], 3).tolist() + [v[3]] for k, v in z.items()}) for j, z in enumerate(O[s]['c3'])]; print('     six', [round(z['con_c'][0], 3) for z in O[s]['c6']], 'straight', [round(z['con'][0], 3) for z in O[s]['c6']])
    print(lab, 'contrast straight', np.round(O['contrast', 'con'], 3).tolist(), 'with curved', np.round(O['contrast', 'con_c'], 3).tolist())
for lab in ('main', 'loose', 'strict'):
    for s in ('survey', 'metes'):
        for z in [R[lab][s]['all']] + R[lab][s]['c3'] + R[lab][s]['c6']:
            for k in z: z[k] = z[k][:4]
F['odd'] = (F.st == 'GA') | (F.st.isin(['KY', 'TN']) & (F.lon < -88)); cu = (un & F.R1.notna() & (F.R2 > .5) & (F.R2 > F.R1) & (F.phi0.abs() < 15)).values; den = (F.read.values | cu) * 1.; m = ((F.sys == 'metes') & ~F.odd).values; R['strict_east'] = dict(out=int(((F.sys == 'metes') & F.odd).sum()), c3=[rat(F.con.values + cu, den, m & (F.c3 == j).values)[:4] for j in range(3)], compass=rat(F.cd.values, F.read.values * 1., m)[:4], compass_odd=rat(F.cd.values, F.read.values * 1., ((F.sys == 'metes') & F.odd).values)[:4]); print('older states without Georgia and the far west of Kentucky and Tennessee', R['strict_east'])
sl = {}
for a_, b_ in ((3, 8), (8, 40)):
    for s in ('survey', 'metes'): mm = ((F.sys == s) & (F.s >= a_) & (F.s < b_)).values; sl[s, a_] = [rat(F.con.values + cu, den, mm & (F.c3 == j).values)[:4] for j in range(3)]
R['by_slope'] = sl; print({k: [(round(x[0], 3), x[3]) for x in v] for k, v in sl.items()})
pickle.dump(R, open(CACHE / 'us_survey_test.pkl', 'wb')); print('done')
