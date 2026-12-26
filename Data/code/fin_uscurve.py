
# Contour rows that curve: how many American fields have them, and what they change in the comparison of surveyed and older states
import sys; sys.path.insert(0, '.'); from ana import *; import pickle
Q = pd.read_pickle(CACHE / 'us_curve.pkl'); S = pd.read_pickle(CACHE / 'us_curve_smp.pkl'); F = pd.read_pickle(CACHE / 'rowdir/us_rows.pkl').drop(columns=['ll']); F['i'] = np.arange(len(F)); F['read'] = (F.peak > .5) & F.r.notna(); cd = lambda x: np.minimum(x % 90, 90 - x % 90); F['asp'] = cd(F.dn); F['con'] = np.where(F.read, np.cos(2 * np.radians(90 - ang(F.r, F.dn))) > .9, False); F['down'] = np.where(F.read, np.cos(2 * np.radians(90 - ang(F.r, F.dn))) < -.9, False)
Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz; b = Q.sort_values('key').groupby('n').tail(1).set_index('n'); b['i'] = S.i.loc[b.index].values; b['curved'] = (b.R2 > .5) & (b.R2 > b.R1) & (b.phi0.abs() < 15); F = F.merge(b[['i', 'curved', 'R1', 'R2', 'phi0', 'turn']], on='i', how='left'); F['w'] = np.where(F.read, F.read.sum() / F.curved[F.read].notna().sum(), 1.) * F.curved.notna()
B = [0, 15, 30, 45.01]; fb = pd.factorize(F.grp)[0]; nb = fb.max() + 1; W = np.random.default_rng(3).multinomial(nb, np.ones(nb) / nb, size=1000).astype(float); R = {}
def share(num, den, k):
    a, d = np.bincount(fb[k], num[k], minlength=nb), np.bincount(fb[k], den[k], minlength=nb); q = (W @ a) / np.maximum(W @ d, 1e-9); return float(a.sum() / d.sum()), float(q.std())
cu = F.curved.fillna(False).astype(bool).values; w = F.w.values; rd = F.read.values; R['curved_unread'] = share(cu * 1., np.ones(len(F)), (~rd) & (w > 0)); R['curved_read'] = share(cu * 1., np.ones(len(F)), rd & (w > 0)); R['curved_all'] = share(cu * w, w, w > 0); R['n'] = (int(((~rd) & (w > 0)).sum()), int((rd & (w > 0)).sum())); print({k: np.round(v, 3) for k, v in R.items()})
leg = rd | cu; any_ = (F.con.values & rd) | cu; dn_ = F.down.values & rd & ~cu; R['by'] = {}
for s in ('survey', 'metes'):
    for nm, flt in (('all', F.s > 0), ('3-8', F.s < 8)):
        O = []
        for lo, hi in zip(B[:-1], B[1:]):
            k = ((F.sys == s) & (F.asp >= lo) & (F.asp < hi) & flt).values & (w > 0); O.append((lo, min(hi, 45), share(any_ * w, leg * w, k), share(F.con.values * rd * w, rd * w, k), share(dn_ * w, leg * w, k), share(cu * w, w, k), int(k.sum())))
        R['by'][(s, nm)] = O; print(s, nm, [(x[0], 'with curved', np.round(x[2], 3).tolist(), 'straight only', np.round(x[3], 3).tolist(), 'downhill', round(x[4][0], 3), 'curved', np.round(x[5], 3).tolist(), x[6]) for x in O])
    k = (F.sys == s).values & (w > 0); R['by'][(s, 'tot')] = (share(any_ * w, leg * w, k), share(cu * w, w, k), share((~rd) * w, w, k)); print(s, np.round(R['by'][(s, 'tot')], 3).tolist())
# the same with a random part of the unread photographs sorted by eye; the bearing of the slope and the state were joined afterwards, though a north-up picture with the contour drawn on it shows the bearing
import json; ey = json.load(open(CACHE / 'us_curve_eye.json')); have = sorted(int(p.name[:5]) for p in (CACHE / 'chips_us').glob('*.png')); m = S.loc[have]; m = m[m.grp2 == 'unread'].copy(); m['yes'] = m.index.isin(ey['yes']); m['may'] = m.index.isin(ey['maybe']); m = m[['i', 'yes', 'may']].merge(F[['i', 'sys', 'asp', 'curved', 'read']], on='i'); R['eye_n'] = (len(m), int(m.yes.sum()), int(m.may.sum()), int(m.curved.astype(bool).sum())); R['eye_agree'] = int((m.yes & m.curved.astype(bool)).sum()); R['straight'], R['eye'], R['eye_unread'] = {}, {}, {}; print('by eye: seen, yes, unclear, found by the test', R['eye_n'], 'both', R['eye_agree'])
ones = np.ones(len(F))
for s in ('survey', 'metes'):
    R['straight'][s], R['eye'][s], R['eye_unread'][s] = [], [], []
    for lo, hi in zip(B[:-1], B[1:]):
        k = ((F.sys == s) & (F.asp >= lo) & (F.asp < hi)).values; st = share(F.con.values * 1., ones, k & rd); pr = rd[k].mean(); e = m[(m.sys == s) & (m.asp >= lo) & (m.asp < hi)]; adj = lambda q: float((pr * st[0] + (1 - pr) * q) / (pr + (1 - pr) * q)); R['straight'][s].append((*st, int((k & rd).sum()))); R['eye'][s].append((adj(e.yes.mean()), adj((e.yes | e.may).mean()))); R['eye_unread'][s].append((float(e.yes.mean()), float((e.yes | e.may).mean()), len(e), float(1 - pr)))
    print(s, 'straight', np.round([x[0] for x in R['straight'][s]], 3), 'with curved by eye', np.round(R['eye'][s], 3).tolist(), 'unread by eye', np.round(R['eye_unread'][s], 3).tolist())
F.to_pickle(CACHE / 'us_curve_all.pkl'); pickle.dump(R, open(CACHE / 'fin_uscurve.pkl', 'wb')); print('done')
