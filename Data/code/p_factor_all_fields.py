# One more pass over the census: support-practice factor of field direction for every hillslope cropland field, by country, quarter-degree cell and World Reference Base soil group
import sys; sys.path.insert(0, '.'); from agglib import *; import pickle, time, rasterio
from collections import OrderedDict
PX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 28., 100.]); PY = np.array([1., .6, .5, .5, .6, .7, .8, .9, 1., 1.]); KR = 0.2372401; X0, Y0, RES = -180., 83.999167206, 0.0020833330000008749
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); NC = len(ci) + 1; cont = np.r_[['none'], ci.CONTINENT.values]; RM = pickle.load(open(CACHE / 'row_dirs.pkl', 'rb')); EB, TB = RM['EB'], RM['TB']; pj = RM['P'].reshape(-1, 36); SV = np.array([3, 5, 8, 12, 16, 20, 30, 40.001])
dg = np.arange(0, 91); ES = np.stack([(pj * np.sqrt(np.abs(np.sin(np.radians(d - 5. * np.arange(36)))))[None]).sum(1) for d in dg], 1)        # mean of the square root of |sin| for rows of today, by class of field and angle between long side and contour
_w = np.load(CACHE / 'p_factor_within_fields.npz'); WF, WA, WAB, WSB = _w['F'], _w['A0'], _w['AB'], _w['SB']; ER = 1 - KR        # what the bending of slopes inside fields takes from straight rows, by size and slope (p_factor_within_fields.py)
_T = OrderedDict()
def tile(k):
    if k in _T: _T.move_to_end(k); return _T[k]
    p = CACHE / f'wrb/t_{k[0]}_{k[1]}.tif'; a = rasterio.open(p).read(1) if p.exists() else None; _T[k] = a
    if len(_T) > 60: _T.popitem(last=False)
    return a
def wrb(lon, lat):
    r = ((Y0 - lat) / RES).astype('i8'); c = ((lon - X0) / RES).astype('i8'); t = (r // 4096) * 100 + c // 4096; o = np.full(len(r), 255, 'u1')
    for q in np.unique(t):
        a = tile((int(q) // 100, int(q) % 100)); m = t == q
        if a is not None: o[m] = a[np.minimum(r[m] % 4096, a.shape[0] - 1), np.minimum(c[m] % 4096, a.shape[1] - 1)]
    return np.where(o < 30, o, 30)
def fields(E, W):
    """hillslope cropland fields of one file, with the factor of the rows of today and of rows on the contour"""
    s, th, A, el, ar = cols(E); k = (s >= 3) & (s < 40) & ((W == 40) | (W == 0)); E, s, th, A, el, ar = E[k], s[k], th[k], A[k], el[k], ar[k]; c = country(E['lon'], E['lat']).astype('i8'); c = np.where(c < NC, c, 0); co = cont[c]; gi = np.select([co == 'North America', co == 'South America', co == 'Europe'], [0, 1, 2], 3); e = np.clip(np.digitize(el, EB) - 1, 0, 3); t = np.clip(np.digitize(th, TB) - 1, 0, 2); es = ES[(gi * 4 + e) * 3 + t, np.round(th).astype(int).clip(0, 90)]; ia, ib = np.digitize(ar, WAB) - 1, np.clip(np.digitize(s, WSB) - 1, 0, 4); es = np.clip(ER - WA[ia, ib] - WF[ia, ib] * (ER - es), 0, 1); p0 = np.interp(s, PX, PY); return E, s, th, A, el, ar, c, p0, p0 + (1 - p0) * es, p0 + (1 - p0) * (1 - KR)
if __name__ == '__main__':
    part, npart = int(sys.argv[1]), int(sys.argv[2]); F = sorted(glob.glob(str(CACHE / 'census2025/*.npy')))[part::npart]; t0 = time.time(); PC = np.zeros((NC, 8)); PG = np.zeros((720, 1440, 4)); PW = np.zeros((31, 7, 10)); D = {}
    for i, p in enumerate(F):
        E = np.load(p); q = CACHE / 'census2025_wc' / os.path.basename(p); W = np.load(q) if q.exists() else np.zeros(len(E), 'u1')
        if len(E) == 0: continue
        ok = (E['s45'] >= 300) & (E['s45'] < 4000); E, W = E[ok], W[ok]
        if len(E) == 0: continue
        E, s, th, A, el, ar, c, p0, pn, pr = fields(E, W); g = wrb(E['lon'].astype('f8'), E['lat'].astype('f8')).astype('i8'); long_ = el >= 1.5; one = np.ones(len(s))
        for j, v in enumerate((one, ar, ar * pn, ar * p0, ar * pr, long_ * 1., long_ * ar, long_ * ar * A)): PC[:, j] += np.bincount(c, v, minlength=NC)
        ix = ((90 - E['lat']) / .25).astype(int).clip(0, 719) * 1440 + ((E['lon'] + 180) / .25).astype(int).clip(0, 1439)
        for j, v in enumerate((one, ar, ar * pn, ar * p0)): PG[..., j] += np.bincount(ix, v, minlength=720 * 1440).reshape(720, 1440)
        sm = np.clip(np.digitize(s, SV) - 1, 0, 6); iw = g * 7 + sm
        for j, v in enumerate((one, ar, ar * pn, ar * p0, long_ * 1., long_ * ar, long_ * A, long_ * ar * A, long_ * ar * (th < 30), long_ * ar * (th > 60))): PW[..., j] += np.bincount(iw, v, minlength=217).reshape(31, 7)
        key = g * 100000 + (np.floor(E['lat']).astype('i8') + 90) * 360 + np.floor(E['lon']).astype('i8') + 180; kk, inv = np.unique(key, return_inverse=True); M = np.column_stack([np.bincount(inv, v) for v in (long_ * ar, long_ * ar * A, ar, ar * pn, ar * p0, long_ * ar * (th < 30))])
        for a, b in zip(kk.tolist(), M): D[a] = D.get(a, 0) + b
        if i % 40 == 0: print(i, len(F), round(time.time() - t0), flush=True)
    pickle.dump(dict(PC=PC, PG=PG, PW=PW, D=D), open(CACHE / f'p_factor_all_fields_{part}.pkl', 'wb')); print('done', round(time.time() - t0), flush=True)
