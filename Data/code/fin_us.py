
# United States: land divided by the rectangular survey against land divided piece by piece
import sys; sys.path.insert(0, '.'); from agglib import *; import geopandas as gpd, shapely, pickle, warnings; warnings.filterwarnings('ignore')
MB = set('ME NH VT MA RI CT NY NJ PA DE MD VA WV NC SC GA KY TN'.split()); PL = set('AL AR AZ CA CO FL IA ID IL IN KS LA MI MN MO MS MT ND NE NM NV OH OK OR SD UT WA WI WY'.split())      # Texas has its own systems and is left out; Ohio is mixed but mostly surveyed
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); us = int(np.flatnonzero(ci.ADM0_A3 == 'USA')[0]) + 1; O = []
for z in range(10, 20):
    for f in glob.glob(str(CACHE / f'census2025/z{z:02d}_*.npy')):
        E, W = load(f, smin=3)
        if len(E) == 0: continue
        s, th, A, e, ar = cols(E); k = (s < 40) & (e >= 1.5) & (ar >= 2000) & ((W == 40) | (W == 0)) & (country(E['lon'], E['lat']) == us) & (E['lat'] < 49.4) & (E['lat'] > 24)
        if k.any(): O.append(pd.DataFrame(dict(lon=E['lon'][k], lat=E['lat'][k], dir=(E['az'][k] / 100.).astype('f4'), dn=(E['d45'][k] / 100.).astype('f4'), s=s[k].astype('f4'), th=th[k].astype('f4'), A=A[k].astype('f4'), area=ar[k].astype('f4'))))
D = pd.concat(O, ignore_index=True); st = pd.read_pickle(CACHE / 'ne/us_states.pkl')[['postal', 'geometry']]; j = gpd.sjoin(gpd.GeoDataFrame(D[['lon']], geometry=gpd.points_from_xy(D.lon, D.lat), crs=4326), gpd.GeoDataFrame(st, geometry='geometry', crs=4326), predicate='within', how='left'); D['st'] = j[~j.index.duplicated()].postal.values
D['sys'] = np.where(D.st.isin(PL), 'survey', np.where(D.st.isin(MB), 'metes', np.where(D.st == 'TX', 'texas', ''))); D['card'] = np.minimum(D.dir % 90, 90 - D.dir % 90); D['asp'] = np.minimum(D.dn % 90, 90 - D.dn % 90); D['cell'] = np.floor(D.lat).astype(int) * 1000 + np.floor(-D.lon).astype(int)
def cl(v, g):
    g = pd.factorize(g)[0]; n = np.bincount(g); y = np.bincount(g, v); m = y.sum() / n.sum(); return m, np.sqrt(((y - m * n) ** 2).sum()) / n.sum(), int(n.sum())
R = {}; h = D[D.sys != '']
for s_, g in h.groupby('sys'): R[s_] = dict(A=cl(g.A.values, g.cell), card5=cl((g.card < 5).values * 1., g.cell), slope=[(a, cl(q.A.values, q.cell)) for a, q in g.groupby(pd.cut(g.s, [3, 5, 8, 12, 16, 20, 40]), observed=True)], asp=[(a.mid, cl((q.A.abs() > .9).values * 1., q.cell), cl(q.A.values, q.cell)) for a, q in g.groupby(pd.cut(g.asp, np.arange(0, 46, 5), include_lowest=True), observed=True)], hist=np.histogram(g.card, np.arange(0, 46, 1))[0], n=len(g))
S = D.groupby('st').agg(n=('A', 'size'), A=('A', 'mean'), Aw=('A', lambda x: np.average(x, weights=D.area[x.index])), card5=('card', lambda x: (x < 5).mean())); gi = pd.DataFrame(dict(i=np.floor((50 - D.lat) / .5).astype(int), j=np.floor((D.lon + 125) / .5).astype(int), c=(D.card < 5) * 1., A=D.A)); M = gi.groupby(['i', 'j']).agg(n=('c', 'size'), c=('c', 'mean'), A=('A', 'mean')).reset_index()
pickle.dump(dict(R=R, S=S, M=M, n=len(D)), open(CACHE / 'fin_us.pkl', 'wb')); print(len(D)); [print(k, v['n'], 'A', np.round(v['A'], 3), 'within 5 deg', np.round(v['card5'], 3)) for k, v in R.items()]; print(S[S.n > 500].round(3).sort_values('card5').to_string())
