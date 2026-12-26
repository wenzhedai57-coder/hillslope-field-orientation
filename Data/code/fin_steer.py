# The same fields in early and late photographs: have rows left the edges of fields, and have they turned to the contour, while satellite steering spread?
import sys, os; sys.path.insert(0, '.'); from ana import *; import pickle
NB = 2000; EL, SY = {'KS': 'survey', 'MN': 'survey', 'KY': 'metes', 'PA': 'metes'}, {}
def best(Q, F, pers=('early', 'late')):
    """one reading per field and period: the photograph with the highest share of energy in one direction; rows that bend with the hill where no single direction is read"""
    Q = Q[Q.get('err', pd.Series(index=Q.index, dtype=object)).isna()].copy(); O = F.copy()
    for p in pers:
        q = Q[(Q.per == p)]; b = q[q.r.notna()].sort_values('peak').groupby('n').tail(1).set_index('n'); O[p + '_r'] = b.r.reindex(O.i).values; O[p + '_k'] = (b.peak.reindex(O.i).values > .5); O[p + '_has'] = O.i.isin(q.n).values; yr = b['date'].str[:4].astype(float) if 'date' in b else pd.Series(np.nan, index=b.index); O[p + '_y'] = yr.reindex(O.i).values
        if 'R1' in q: c = q[q.R1.notna()].copy(); c['key'] = np.maximum(c.R1, c.R2) * c.nz; c = c.sort_values('key').groupby('n').tail(1).set_index('n'); cu = (c.R2 > .5) & (c.R2 > c.R1) & (c.phi0.abs() < 15); O[p + '_c'] = cu.reindex(O.i).fillna(False).astype(bool).values & ~O[p + '_k'].values
        else: O[p + '_c'] = False
    return O
def boot(O, seed=1):
    g = pd.factorize(O.grp)[0]; G = g.max() + 1; W = np.random.default_rng(seed).multinomial(G, np.ones(G) / G, size=NB).astype(float); return g, G, W
def comp(O, pers=('early', 'late'), seed=1):
    a, b = pers; ka, kb = O[a + '_k'].values, O[b + '_k'].values; g, G, W = boot(O, seed); R = dict(n=len(O), photos=[int(O[p + '_has'].sum()) for p in pers], read=[int(ka.sum()), int(kb.sum())], blocks=int(G)); both = ka & kb; R['pairs'] = int(both.sum())
    ed = lambda r: np.minimum(ang(r, O.dir.values), 90 - ang(r, O.dir.values)) <= 5; lo = lambda r: ang(r, O.dir.values) <= 5; th = lambda r: 90 - ang(r, O.dn.values); V = {}
    for p in pers: r = np.where(O[p + '_k'], O[p + '_r'], 0.); V[p] = dict(edge=ed(r), long=lo(r), con=th(r) < 15, down=th(r) > 75); V[p]['any'] = (V[p]['con'] & O[p + '_k'].values) | O[p + '_c'].values
    def pair(x, y, k):
        n = np.bincount(g[k], minlength=G); X, Y = np.bincount(g[k], x[k], minlength=G), np.bincount(g[k], y[k], minlength=G); wn = np.maximum(W @ n, 1e-9); d = (W @ Y - W @ X) / wn; q = lambda z: np.percentile(z, [2.5, 97.5]).tolist(); return dict(early=float(X.sum() / n.sum()), late=float(Y.sum() / n.sum()), diff=float((Y.sum() - X.sum()) / n.sum()), ci=q(d), ce=q((W @ X) / wn), cl=q((W @ Y) / wn), n=int(n.sum()))
    asp = np.minimum(O.dn.values % 90, 90 - O.dn.values % 90); cl = {'all': np.ones(len(O), bool), '0-15': asp < 15, '15-30': (asp >= 15) & (asp < 30), '30-45': asp >= 30, 'big': O.area.values >= 1e5, 'big30-45': (O.area.values >= 1e5) & (asp >= 30), 'big0-15': (O.area.values >= 1e5) & (asp < 15)}
    leg = (ka | O[a + '_c'].values) & (kb | O[b + '_c'].values)
    for c, m in cl.items():
        if (both & m).sum() < 20: continue
        R[c] = {k: pair(V[a][k] * 1., V[b][k] * 1., both & m) for k in ('edge', 'long', 'con', 'down')}; R[c]['any'] = pair(V[a]['any'] * 1., V[b]['any'] * 1., leg & m); t = ang(np.where(ka, O[a + '_r'], 0.), np.where(kb, O[b + '_r'], 0.)); n = both & m; R[c]['turned'] = float((t[n] > 15).mean()); R[c]['same5'] = float((t[n] <= 5).mean()); to = n & (t > 15); R[c]['turned_to'] = {k: (float(V[a][k][to].mean()), float(V[b][k][to].mean())) for k in ('edge', 'con', 'down')} if to.sum() > 10 else None; R[c]['nturn'] = int(to.sum())
    return R
def noise(Q):
    """difference between two photographs of one field and period, both read"""
    Q = Q[Q.get('err', pd.Series(index=Q.index, dtype=object)).isna() & (Q.full == True) & (Q.peak > .5)]; O = {}
    for p, q in Q.groupby('per'):
        t = [float(ang(x.r.values[0], x.r.values[1])) for _, x in q.sort_values('date').groupby('n') if len(x) > 1]; t = np.array(t); O[p] = (len(t), float((t > 15).mean()), float((t <= 5).mean()))
    return O
YEAR = {'Kansas_DOQQ_1991': 1991, 'Kansas_DOQQ_2002': 2002, 'doq': 1991, 'fsa': 2003, 'Ky_DOQ_BW_PHASE1_1M': 1995, 'Ky_DOQ_BW_PHASE2_1M': 1998, 'NAIP2004_WEB': 2004, 'DOQ99': 1999}
def dated(Q):
    Q = Q.copy(); Q['date'] = [str(YEAR.get(l) or [w for w in __import__('re').findall(r'20[12]\d', l)][0]) for l in Q.lay]; return Q
def symmetrical(Q, F, NB=2000):
    """mean alignment with the local contour in every photograph of the fields read without early exit, whether or not one direction could be read"""
    Q = Q[(Q.full == True) & Q.R1.notna()].copy(); Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz; b = Q.sort_values('key').groupby(['n', 'per']).tail(1).set_index(['n', 'per']); w = b[['Aloc', 's15', 'key']].unstack('per'); w = w[(w[('key', 'early')] > .4) & (w[('key', 'late')] > .4)]; g = pd.factorize(F.set_index('i').grp.reindex(w.index).values)[0]; G = g.max() + 1; B = np.random.default_rng(1).multinomial(G, np.ones(G) / G, size=NB); n = np.bincount(g); O = {}
    for c in ('Aloc', 's15'): x = (w[(c, 'late')] - w[(c, 'early')]).values; O[c] = (float(w[(c, 'early')].mean()), float(w[(c, 'late')].mean()), float(x.mean()), *np.percentile((B @ np.bincount(g, x)) / (B @ n), [2.5, 97.5]).tolist(), len(w))
    return O
sh = lambda R, c, k: f"{c:>8} {k:5} {R[c][k]['early']:.3f} -> {R[c][k]['late']:.3f}  change {R[c][k]['diff']:+.3f} ({R[c][k]['ci'][0]:+.3f}, {R[c][k]['ci'][1]:+.3f}) n={R[c][k]['n']}"
if __name__ == '__main__':
    P = CACHE / 'fin_steer.pkl'; A = pickle.load(open(P, 'rb')) if P.exists() else {}
    if 'us' in sys.argv[1:]:
        F = pd.read_pickle(CACHE / 'rowdir/us_rows.pkl').drop(columns=['ll', 'r', 'peak', 'second', 'coh', 'date']); F['i'] = np.arange(len(F)); Q = pd.read_pickle(CACHE / 'steer.pkl'); O = best(Q, F); A['noise'] = noise(Q); A['sym'] = symmetrical(Q, F); print('two photographs of one period', A['noise'], 'against the local contour', A['sym']); y = [O[p + '_y'][O[p + '_k']].median() for p in ('early', 'late')]; print('median year', y); A['years'] = y; A['yspan'] = [[float(z) for z in np.percentile(O[p + '_y'][O[p + '_k']], [0, 100])] for p in ('early', 'late')]
        for nm, o in (('US', O), ('survey', O[O.sys == 'survey']), ('metes', O[O.sys == 'metes']), ('belt', O[O.st.isin(['IA', 'IL', 'IN', 'MN', 'ND', 'SD', 'NE', 'KS'])])):
            R = A[nm] = comp(o.reset_index(drop=True)); print('\n' + nm, {k: R[k] for k in ('n', 'photos', 'read', 'pairs', 'blocks')})
            for c in ('all', '0-15', '15-30', '30-45', 'big', 'big0-15', 'big30-45'):
                if c in R: [print(sh(R, c, k)) for k in ('edge', 'con', 'down', 'any')]; print('          turned', round(R[c]['turned'], 3), 'same within 5', round(R[c]['same5'], 3), 'those that turned: before, after', R[c]['turned_to'])
        O.to_pickle(CACHE / 'steer_best.pkl')
    H = pd.read_pickle(CACHE / 'hist_smp.pkl').drop(columns='ll'); H['i'] = np.arange(len(H)); L = []
    for s in ('KS', 'MN', 'KY', 'PA'):
        p = CACHE / f'hist_{s}.pkl'
        if not p.exists() or s not in sys.argv[1:]: continue
        O = best(dated(pd.read_pickle(p)), H[H.st == s].reset_index(drop=True)); O['sys'] = EL[s]; L.append(O); R = A[s] = comp(O); print('\n' + s, {k: R[k] for k in ('n', 'photos', 'read', 'pairs', 'blocks')})
        for c in ('all', '0-15', '30-45', 'big'):
            if c in R: [print(sh(R, c, k)) for k in ('edge', 'con', 'down', 'any')]; print('          turned', round(R[c]['turned'], 3), 'same within 5', round(R[c]['same5'], 3), 'those that turned', R[c]['turned_to'])
    if L:
        O = pd.concat(L, ignore_index=True); O['grp'] = O.st + O.grp.astype(str); O.to_pickle(CACHE / 'hist_best.pkl'); k2 = O.early_k & O.late_k; A['spans'] = {s: [float(O[p + '_y'][k2 & (O.st == s)].median()) for p in ('early', 'late')] for s in O.st.unique()}; A['span'] = [float(O[p + '_y'][k2 & (O.sys == 'survey')].median()) for p in ('early', 'late')]; print('median years, Kansas and Minnesota', A['span'], A['spans'], O[k2].groupby(['st', 'early_y']).size().to_dict())
        for nm, o in (('four', O), ('two surveyed', O[O.sys == 'survey']), ('two older', O[O.sys == 'metes'])):
            if len(o) == 0: continue
            R = A[nm] = comp(o.reset_index(drop=True)); print('\n' + nm, {k: R[k] for k in ('n', 'photos', 'read', 'pairs', 'blocks')}); [print(sh(R, c, k)) for c in ('all', '0-15', '15-30', '30-45', 'big') if c in R for k in ('edge', 'con', 'down', 'any')]
    pickle.dump(A, open(P, 'wb')); print('done')
