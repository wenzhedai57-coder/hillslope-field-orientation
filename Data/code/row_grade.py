# Hillslope area whose fields would meet the American design limit for contour farming: row grade no more than half the slope and no more than 4 % (NRCS code 330, 2017)
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); NC = len(ci) + 1; CONT = np.r_[['none'], ci.CONTINENT.values]; SBN = np.array([3, 5, 8, 12, 16, 20, 30, 40.001]); T = np.zeros((7, 6)); K = {}
for p in sorted(glob.glob(str(CACHE / 'census2025/*.npy'))):
    E, W = load(p, smin=3)
    if len(E) == 0: continue
    s, th, A, e, ar = cols(E); k = (s >= 3) & (s < 40) & (e >= 1.5) & (ar >= 2000) & ((W == 40) | (W == 0))
    if not k.any(): continue
    s, th, ar = s[k], th[k], ar[k]; b = np.clip(np.digitize(s, SBN) - 1, 0, 6); lim = np.minimum(.5, 4 / s); ok = np.sin(np.radians(th)) <= lim; ch = np.degrees(np.arcsin(lim)) / 90; v = np.stack([np.bincount(b, x, minlength=7) for x in (ar, ar * ok, ar * ch, ar * (th < 30), ar * (th < 15), np.ones(len(s)))], 1); T += v; c = os.path.basename(p)[:3]
    cb = p; K[os.path.basename(p)] = v.sum(0)
Q = np.array(list(K.values())); rng = np.random.default_rng(1); W = rng.multinomial(len(Q), np.ones(len(Q)) / len(Q), size=1000); r = lambda j: (T[:, j].sum() / T[:, 0].sum(), *np.percentile((W @ Q[:, j]) / (W @ Q[:, 0]), [2.5, 97.5])); print('area share meeting the limit', np.round(r(1), 4), 'by chance', np.round(r(2), 4), 'within 30 degrees', np.round(r(3), 4), 'within 15', np.round(r(4), 4)); print('by slope', [(f'{SBN[i]:.0f}-{SBN[i + 1]:.0f}', np.round(T[i, 1:5] / T[i, 0], 3).tolist()) for i in range(7)]); pickle.dump(dict(T=T, all={n: r(j) for n, j in (('meets', 1), ('chance', 2), ('w30', 3), ('w15', 4))}, SB=SBN), open(CACHE / 'row_grade.pkl', 'wb')); print('done')
