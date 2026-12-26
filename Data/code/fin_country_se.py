
# Standard errors of the contour alignment of each country, clustered on cells of 1 degree
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); iso = np.r_[['none'], ci.ADM0_A3.values]; name = np.r_[['none'], ci.NAME_LONG.values]; O = []
for p in sorted(glob.glob(str(CACHE / 'census2025/*.npy'))):
    E = np.load(p); W = np.load(CACHE / 'census2025_wc' / os.path.basename(p)); k = (E['s45'] >= 300) & (E['s45'] < 4000) & (E['el'] >= 150) & ((W == 40) | (W == 0)); E = E[k]
    if len(E) == 0: continue
    s, th, A, el, ar = cols(E); c = country(E['lon'], E['lat']).astype('i8'); c = np.where(c < len(iso), c, 0); key = c * 100000 + (np.floor(E['lat']).astype('i8') + 90) * 361 + np.floor(E['lon']).astype('i8') + 180; u, inv = np.unique(key, return_inverse=True); O.append(np.column_stack([u, np.bincount(inv, ar), np.bincount(inv, A * ar), np.bincount(inv)]))
O = np.concatenate(O); u, inv = np.unique(O[:, 0], return_inverse=True); S = np.column_stack([np.bincount(inv, O[:, j]) for j in (1, 2, 3)]); c = (u // 100000).astype(int); R = []
for i in np.unique(c):
    q = S[c == i]; mu = q[:, 1].sum() / q[:, 0].sum(); G = len(q); se = np.sqrt(((q[:, 1] - mu * q[:, 0]) ** 2).sum() * G / max(G - 1, 1)) / q[:, 0].sum(); R.append((iso[i], name[i], int(q[:, 2].sum()), q[:, 0].sum() / 1e4, mu, se, G))
R = pd.DataFrame(R, columns='iso name n ha A se cells'.split()); R.to_pickle(CACHE / 'country_se.pkl'); b = R[(R.ha >= 50000) & (R.n >= 1000)].sort_values('A'); print(len(b)); print(b.head(16).round(3).to_string()); print(b.tail(6).round(3).to_string())
