# Joins the two parts of the pass over all hillslope cropland fields: support-practice factor by country, quarter-degree cell and Reference Soil Group, and the alignment expected from the countries
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle
WN = ['Acrisols', 'Albeluvisols', 'Alisols', 'Andosols', 'Arenosols', 'Calcisols', 'Cambisols', 'Chernozems', 'Cryosols', 'Durisols', 'Ferralsols', 'Fluvisols', 'Gleysols', 'Gypsisols', 'Histosols', 'Kastanozems', 'Leptosols', 'Lixisols', 'Luvisols', 'Nitisols', 'Phaeozems', 'Planosols', 'Plinthosols', 'Podzols', 'Regosols', 'Solonchaks', 'Solonetz', 'Stagnosols', 'Umbrisols', 'Vertisols', 'none']
Z = [pickle.load(open(CACHE / f'p_factor_all_fields_{k}.pkl', 'rb')) for k in (0, 1)]; PC, PG, PW = [Z[0][k] + Z[1][k] for k in ('PC', 'PG', 'PW')]; D = {}
for z in Z:
    for a, b in z['D'].items(): D[a] = D.get(a, 0) + b
t = PC.sum(0); ci = pd.read_csv(CACHE / 'ne/country_index.csv'); iso, nm = np.r_[['none'], ci.ADM0_A3.values], np.r_[['none'], ci.NAME_LONG.values]; m1 = lambda j: np.maximum(PC[:, j], 1); Q = pd.DataFrame(dict(iso=iso, name=nm, n=PC[:, 0], ha=PC[:, 1] / 1e4, P=PC[:, 2] / m1(1), P0=PC[:, 3] / m1(1), Pr=PC[:, 4] / m1(1), A=PC[:, 7] / m1(6))); Q = Q[Q.iso != 'none']
keys = np.array(list(D)); M = np.array([D[k] for k in keys]); g = keys // 100000; w = PW.sum(1); O = []
for k in range(31):
    if w[k, 1] < 2e9: continue        # groups with less than 0.2 Mha
    x = M[g == k]; mu = x[:, 1].sum() / x[:, 0].sum(); se = np.sqrt(((x[:, 1] - mu * x[:, 0]) ** 2).sum()) / x[:, 0].sum(); O.append((WN[k], w[k, 0] / 1e6, w[k, 4] / 1e6, w[k, 1] / 1e10, w[k, 5] / 1e10, mu, se, w[k, 8] / w[k, 5], w[k, 9] / w[k, 5], w[k, 2] / w[k, 1], w[k, 3] / w[k, 1]))
O = pd.DataFrame(O, columns=['wrb', 'n_M', 'n_axis', 'Mha', 'Mha_axis', 'A', 'se', 'con30', 'down30', 'P', 'P0']).sort_values('Mha', ascending=False); X = np.load(CACHE / 'p_factor_soil_groups_0.npy') + np.load(CACHE / 'p_factor_soil_groups_1.npy'); Am = X[..., 2].sum(0) / np.maximum(X[..., 1].sum(0), 1); O['expected'] = [float((X[WN.index(k), :, 1] * Am).sum() / X[WN.index(k), :, 1].sum()) for k in O.wrb]
R = dict(global_=dict(n=t[0], ha=t[1] / 1e4, P=t[2] / t[1], P0=t[3] / t[1], Pr=t[4] / t[1]), country=Q, wrb=O, cells=dict(PG=PG), wrb_country=X, names=WN); pickle.dump(R, open(sys.argv[1] if len(sys.argv) > 1 else CACHE / 'p_factor_results.pkl', 'wb')); print(R['global_']); print(O.round(3).to_string())
