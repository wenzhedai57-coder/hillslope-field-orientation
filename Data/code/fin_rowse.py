
# Standard errors of the contour alignment of rows in each photographed region, clustered on map blocks or cells of 0.1 degree
import sys; sys.path.insert(0, '.'); from ana import *; import pickle, parts_roads
O = {}
for fo, m in (('rowdir', parts_roads.RN), ('rowmax', parts_roads.MXN)):
    for c, nm in m.items():
        d = pd.read_pickle(CACHE / f'{fo}/{c}.pkl'); d = d[(d.peak > .5) & d.r.notna() & (d.el >= 1.5) & (d.s >= 3) & (d.s < 40)]; A = np.cos(2 * np.radians(90 - ang(d.r, d.dn))).values; g = d.grp.astype(str).values if 'grp' in d else (np.floor(d.lon * 10).astype(int) * 10000 + np.floor(d.lat * 10).astype(int)).values; O[nm] = parts_roads.clus(A, g); print(nm, np.round(O[nm], 3), round(float(A.std() / np.sqrt(len(A))), 3))
pickle.dump(O, open(CACHE / 'row_se.pkl', 'wb')); print('done')
