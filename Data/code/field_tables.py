# Crop rows in photographs by field, as CSV files
import sys; sys.path.insert(0, '.'); from ana import *; import pickle, warnings; warnings.filterwarnings('ignore')
O = Path(sys.argv[1]); O.mkdir(parents=True, exist_ok=True); step = sys.argv[2]; az = lambda x: np.mod(x, 180); asp = lambda d: np.minimum(d % 90, 90 - d % 90)
def out(d, name, fmt):
    for c, f in fmt.items():
        if c in d and f is not None: d[c] = d[c].astype(float).round(f)
    d.to_csv(O / name, index=False); print(name, len(d), 'rows', round((O / name).stat().st_size / 1e6, 1), 'MB')
F4 = dict(lon=5, lat=5, area_ha=3, slope_percent=3, fall_line_azimuth=2, long_axis_azimuth=2, elongation=4, row_azimuth=2, clarity=4)
if step == 'rows':
    NM = dict(at='Austria', be_wal='Wallonia', hr='Croatia', cz='Czech Republic', fr='France', de_bw='Baden-Württemberg', de_by='Bavaria', de_he='Hesse', de_sax='Saxony', de_th='Thuringia', it_1='Italy (north)', pt='Portugal', si='Slovenia', es='Spain', jp='Japan', us_rows='United States'); MX = {'Brazil-Flooding-May24': 'Brazil (south)', 'Morocco-Earthquake-Sept-2023': 'Morocco', 'southafrica-flooding22': 'South Africa', 'Kahramanmaras-turkey-earthquake-23': 'Türkiye'}; L = []
    for fo, m in (('rowdir', NM), ('rowmax', MX)):
        for p, nm in m.items(): d = pd.read_pickle(CACHE / f'{fo}/{p}.pkl'); d = d.assign(region=nm); print(nm, len(d), [c for c in d.columns if c not in ('region',)]) if p in ('at', 'us_rows', 'Morocco-Earthquake-Sept-2023') else None; L.append(d)
    R = pd.concat(L, ignore_index=True); ok = (R.peak > .5) & R.r.notna(); q = R[ok & (R.el >= 1.5)]; thr, ths, off = 90 - ang(q.r, q.dn), 90 - ang(q.az, q.dn), ang(q.r, q.az); print('elongated fields with a row direction', len(q), 'A of rows and long axes', round(np.cos(2 * np.radians(thr)).mean(), 3), round(np.cos(2 * np.radians(ths)).mean(), 3)); print((off < 30).groupby(q.region).mean().round(3).to_dict())
    out(pd.DataFrame(dict(region=R.region, lon=R.lon, lat=R.lat, area_ha=R.area / 1e4, slope_percent=R.s, fall_line_azimuth=R.dn % 360, long_axis_azimuth=az(R.az), elongation=R.el, row_azimuth=az(R.r), clarity=R.peak, row_direction_accepted=ok.astype(int))), 'rows_in_photographs.csv', F4)
    # United States with the kind of land division
    F = pd.read_pickle(CACHE / 'rowdir/us_rows.pkl').drop(columns=['ll']); F['i'] = np.arange(len(F)); F['read'] = (F.peak > .5) & F.r.notna(); Q = pd.read_pickle(CACHE / 'us_curve.pkl'); S = pd.read_pickle(CACHE / 'us_curve_smp.pkl'); Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz; b = Q.sort_values('key').groupby('n').tail(1).set_index('n'); b['i'] = S.i.loc[b.index].values; F = F.merge(b[['i', 'R1', 'R2', 'phi0']], on='i', how='left')
    cu = ~F.read & F.R1.notna() & (F.R2 > .5) & (F.R2 > F.R1) & (F.phi0.abs() < 15); th = 90 - ang(F.r, F.dn); con = np.where(F.read, th < 15, cu); leg = F.read | cu; c3 = np.digitize(asp(F.dn), [15, 30])
    for s in ('survey', 'metes'): m = (F.sys == s) & leg; print(s, [round(float(con[m & (c3 == j)].mean()), 3) for j in range(3)], int(m.sum()))
    out(pd.DataFrame(dict(state=F.st, land_division=F.sys.map({'survey': 'rectangular survey', 'metes': 'irregular division'}), block=pd.factorize(F.grp)[0], lon=F.lon, lat=F.lat, area_ha=F.area / 1e4, slope_percent=F.s, fall_line_azimuth=F.dn % 360, long_axis_azimuth=az(F.az), elongation=F.el, photograph_date=F['date'] if 'date' in F else '', row_azimuth=np.where(F.read, az(F.r), np.nan), clarity=F.peak, curved_rows_along_contour=np.where(leg, cu * 1., np.nan), worked_on_contour=np.where(leg, con * 1., np.nan))), 'united_states_rows.csv', F4 | dict(worked_on_contour=0, curved_rows_along_contour=0))
    # France, rows digitized by hand
    f = pd.read_pickle(CACHE / 'fr_manual.pkl'); print('France', list(f.columns)); k = (f.peak > .5) & f.r.notna(); e = ang(f.r, f.man)[k]; print(len(f), int(k.sum()), 'median', round(float(e.median()), 2), 'below 15', round(float((e < 15).mean()), 3)); d = dict(row_azimuth_by_hand=az(f.man), row_azimuth_detected=az(f.r), clarity=f.peak, row_direction_accepted=k.astype(int))
    if 'lon' in f: d = dict(lon=f.lon, lat=f.lat) | d
    if 'ID_PARCEL' in f: d = dict(parcel=f.ID_PARCEL) | d
    out(pd.DataFrame(d), 'france_rows_by_hand.csv', dict(lon=5, lat=5, row_azimuth_by_hand=2, row_azimuth_detected=2, clarity=4))
if step == 'time':
    from fin_hist3 import table
    ed = lambda r, a: np.minimum(ang(r, a), 90 - ang(r, a)) <= 5
    def tab(H, extra):
        d = dict(state=H.st, block=H.grp.astype(str), lon=H.lon, lat=H.lat, area_ha=H.area / 1e4, slope_percent=H.s, fall_line_azimuth=H.dn % 360, long_side_azimuth=az(H.dir), elongation=H.el)
        for p in ('early', 'late'): d |= {p + '_year': H[p + '_y'], p + '_row_azimuth': np.where(H[p + '_k'], az(H[p + '_r'].astype(float)), np.nan)}
        return pd.DataFrame(d | extra)
    fm = dict(lon=5, lat=5, area_ha=3, slope_percent=3, fall_line_azimuth=2, long_side_azimuth=2, elongation=4, early_row_azimuth=2, late_row_azimuth=2, early_year=0, late_year=0); U = pd.read_pickle(CACHE / 'steer_best.pkl'); H = pd.read_pickle(CACHE / 'hist_best.pkl')
    for nm, X in (('US', U), ('four states', H)):
        k = (X.early_k & X.late_k).values.astype(bool); a, b = X.early_r[k].astype(float), X.late_r[k].astype(float); print(nm, len(X), 'pairs', int(k.sum()), 'edge', round(ed(a, X.dir[k]).mean(), 4), round(ed(b, X.dir[k]).mean(), 4), 'contour', round((90 - ang(a, X.dn[k]) < 15).mean(), 4), round((90 - ang(b, X.dn[k]) < 15).mean(), 4), 'turned', round((ang(a, b) > 15).mean(), 4))
    out(tab(U, {p + '_curved_rows': np.where(U[p + '_k'].astype(bool) | U[p + '_c'].astype(bool), U[p + '_c'] * 1., np.nan) for p in ('early', 'late')}), 'united_states_early_and_late.csv', fm | dict(early_curved_rows=0, late_curved_rows=0))
    L = []
    for s in ('KS', 'MN', 'KY', 'PA'): Q = table(s); b = Q.sort_values('key').groupby(['n', 'per']).tail(1).set_index(['n', 'per']).unstack('per'); b = b[(b['key', 'early'] > .4) & (b['key', 'late'] > .4)]; L.append(pd.DataFrame({f'{m}_{p}': b[m, p] for m in ('fol', 'bend') for p in ('early', 'late')}))
    c = pd.concat(L); print('compared for curved rows', len(c), c.mean().round(4).to_dict()); H = H.set_index('i') if 'i' in H else H; c = c.reindex(H.index); out(tab(H, dict(early_curved_rows=c.bend_early, late_curved_rows=c.bend_late)), 'four_states_early_and_late.csv', fm | dict(early_curved_rows=0, late_curved_rows=0))
