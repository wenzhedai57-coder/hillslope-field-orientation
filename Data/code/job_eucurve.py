
# Do rows curve with the contour in the photographed fields of Europe and Japan? A sample of fields that gave no single direction, and of fields that did
import sys, os; sys.path.insert(0, '.'); from curvelib import *; import rowlib; from rowlib import *; import pandas as pd, warnings, traceback; warnings.filterwarnings('ignore'); cv2.setNumThreads(1); C = '.'
MAP = dict(cz='CZE', at='AUT', hr='HRV', de_th='TH', de_by='BY', it_1='ITA', pt='PRT', es='ESP', fr='FRA', de_bw='BW', de_he='HE', de_sax='SN', jp='JPN', be_wal='BEW', si='SVN'); NU, NR, NC = map(int, sys.argv[1:4])
class M:
    def __init__(s, k): s.k = k
    def transform(s, x, y, direction=None): return np.degrees(np.asarray(x) / s.k / R0), np.degrees(2 * np.arctan(np.exp(np.asarray(y) / s.k / R0)) - np.pi / 2)
class O_: pass
def fetch2(iso, ll, gsd=.4, maxm=420.):
    c = shapely.get_coordinates(shapely.get_exterior_ring(ll)); lat = c[:, 1].mean(); k = math.cos(math.radians(lat)); X = np.radians(c[:, 0]) * R0; Y = R0 * np.log(np.tan(np.pi / 4 + np.radians(c[:, 1]) / 2)); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); x0, x1 = max(X.min() - 4 / k, cx - maxm / 2 / k), min(X.max() + 4 / k, cx + maxm / 2 / k); y0, y1 = max(Y.min() - 4 / k, cy - maxm / 2 / k), min(Y.max() + 4 / k, cy + maxm / 2 / k); kind, u, q = SRC[iso]; r = tiles(u, q, x0, y0, x1, y1) if kind == 't' else wms(u, x0, y0, x1, y1, gsd / k)
    if r is None: return None
    im, px, ox, oy = r; ring = np.column_stack([(X - ox) / px, (oy - Y) / px]); g = px * k
    if kind == 't': a, b = max(int((x0 - ox) / px), 0), max(int((oy - y1) / px), 0); A, B = int((x1 - ox) / px) + 1, int((oy - y0) / px) + 1; im = im[b:B, a:A]; ring = ring - [a, b]; ox += a * px; oy -= b * px
    m = np.zeros(im.shape[:2], 'u1'); cv2.fillPoly(m, [np.round(ring).astype('i4')], 1); d = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(d.max()) * g); m = d * g > er; T = O_(); T.c, T.f = ox * k, oy * k; return np.moveaxis(im[..., ::-1], 2, 0), cv2.cvtColor(im, cv2.COLOR_BGR2GRAY), g, m, 0., T, M(k), ring
def one(a):
    c, i, ll, keep = a
    try:
        r = fetch2(MAP[c], ll)
        if r is None: return None
        q = local(r)
        if q is None: return None
        p = rows(np.moveaxis(r[0], 0, 2)[..., ::-1].astype('u1').copy(), r[2], r[3]); e = dict(c=c, i=i, r=p[0], peak=p[1], **q[0])
        if keep: im = np.moveaxis(r[0], 0, 2)[..., ::-1].astype('u1').copy(); (y, x, s, con, conv, S) = q[1]; f = 420 / max(im.shape[:2]); b = cv2.resize(im, None, fx=f, fy=f, interpolation=cv2.INTER_AREA if f < 1 else cv2.INTER_CUBIC); lab = cv2.cvtColor(b, cv2.COLOR_BGR2LAB); lab[..., 0] = cv2.createCLAHE(2.5, (6, 6)).apply(lab[..., 0]); cv2.imwrite(f'{C}/chips_eu/{c}_{i:05d}.png', cv2.cvtColor(lab, cv2.COLOR_LAB2BGR)); np.savez(f'{C}/chips_eu/{c}_{i:05d}.npz', ring=r[7] * f, y=(y + .5) * s * f, x=(x + .5) * s * f, con=con, f=f, g=r[2])
        return e
    except Exception: return dict(c=c, i=i, err=traceback.format_exc()[-120:])
os.makedirs(f'{C}/chips_eu', exist_ok=True); os.makedirs(f'{C}/eucurve', exist_ok=True)
for c in MAP:
    out = f'{C}/eucurve/{c}.pkl'
    if os.path.exists(out): continue
    t0 = time.time(); V = pd.read_pickle(f'{C}/rowdir/{c}.pkl'); rd = (V.peak > .5) & V.r.notna(); g = np.random.default_rng(3); u, v = np.flatnonzero(~rd), np.flatnonzero(rd); u = g.permutation(u)[:NU]; v = g.permutation(v)[:NR]; J = [(c, int(i), V.ll[i], k < NC) for k, i in enumerate(u)] + [(c, int(i), V.ll[i], False) for i in v]
    with cf.ThreadPoolExecutor(8) as ex: R = [e for e in ex.map(one, J) if e]
    d = pd.DataFrame(R); d['read'] = rd.values[d.i]; d.to_pickle(out); ok = d[d.R1.notna()]; ok = ok.assign(cu=(ok.R2 > .5) & (ok.R2 > ok.R1) & (ok.phi0.abs() < 15)); print(c, len(d), 'unread', int((~ok.read).sum()), 'curved', round(float(ok.cu[~ok.read].mean()), 3), 'read', int(ok.read.sum()), 'curved', round(float(ok.cu[ok.read].mean()), 3), round(time.time() - t0), 's', flush=True)
print('done', flush=True)
