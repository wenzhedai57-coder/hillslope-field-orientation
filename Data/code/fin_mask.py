
# What the land-cover mask removes on slopes of 2 % and more, where alone land cover was looked up, and how much land lies flatter
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle
B = [0, 2, 3, 40, 1e9]; T = np.zeros((4, 2, 2))
for p in sorted(glob.glob(str(CACHE / 'census2025/*.npy'))):
    E = np.load(p); q = CACHE / 'census2025_wc' / os.path.basename(p); W = np.load(q) if q.exists() else np.zeros(len(E), 'u1'); ok = E['s45'] < 65000; E, W = E[ok], W[ok]
    if len(E) == 0: continue
    s = E['s45'] / 100.; b = np.digitize(s, B) - 1; c = ((W == 40) | (W == 0)).astype(int); ix = b * 2 + c; a = E['area'].astype('f8'); T[..., 0] += np.bincount(ix, minlength=8).reshape(4, 2); T[..., 1] += np.bincount(ix, a, minlength=8).reshape(4, 2)
pickle.dump(T, open(CACHE / 'fin_mask.pkl', 'wb')); print('Mha by slope class (0-2, 2-3, 3-40, above) and mask (out, in)', np.round(T[..., 1] / 1e10, 1).tolist()); print('hillslope polygons in', T[2, 1, 0], 'out', T[2, 0, 0], 'share removed', T[2, 0] / T[2].sum(0), 'crop share at 2-3 %', T[1, 1] / T[1].sum(0)); print('done')
