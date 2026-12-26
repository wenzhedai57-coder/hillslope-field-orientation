
# Nearest road of every sampled hillslope field: its direction and distance (Overture Maps transportation, release 2026-12-16)
from homelib import *
import shapely, scipy.spatial as ssp, pickle, xml.etree.ElementTree as ET, urllib.parse
REL = 'release/2026-12-16.0/theme=transportation/type=segment/'; BK = 'https://overturemaps-us-west-2.s3.amazonaws.com/'
PUBLIC = {'motorway', 'trunk', 'primary', 'secondary', 'tertiary', 'unclassified', 'residential', 'living_street'}; FARM = {'track', 'service', 'unknown'}
def footers():
    p = CACHE / 'overture_roads_idx.pkl'
    if p.exists(): return pickle.load(open(p, 'rb'))
    x = urllib.request.urlopen(f'{BK}?list-type=2&prefix={urllib.parse.quote(REL)}&max-keys=1000', timeout=60).read(); r = ET.fromstring(x); ns = {'s': r.tag.split('}')[0].strip('{')}; K = [(BK + c.find('s:Key', ns).text, int(c.find('s:Size', ns).text)) for c in r.findall('s:Contents', ns)]
    def one(u):
        for a in range(5):
            try: m = pq.ParquetFile(HF(*u)).metadata; break
            except Exception: time.sleep(2)
        nm = [m.schema.column(i).path for i in range(m.num_columns)]; ib = [nm.index(q) for q in ('bbox.xmin', 'bbox.ymin', 'bbox.xmax', 'bbox.ymax')]; f = lambda g, i, k: getattr(m.row_group(g).column(ib[i]).statistics, k)
        return None, np.array([[f(g, 0, 'min'), f(g, 1, 'min'), f(g, 2, 'max'), f(g, 3, 'max')] for g in range(m.num_row_groups)])
    with cf.ThreadPoolExecutor(3) as ex: R = list(ex.map(one, K))
    S = np.concatenate([r[1] for r in R]); F = np.concatenate([np.column_stack([np.full(len(r[1]), i), np.arange(len(r[1]))]) for i, r in enumerate(R)]); o = (K, S, F); pickle.dump(o, open(p, 'wb')); return o
_I = None
import functools
@functools.lru_cache(3)
def meta(f):
    for a in range(5):
        try: return pq.ParquetFile(HF(*_I[0][f])).metadata
        except Exception: time.sleep(2)
def roads(w, s, e, n, maxrg=60):
    """road pieces in a box: start and end coordinates and class code (1 public road, 2 farm track or service road)"""
    global _I
    if _I is None: _I = footers()
    K, S, F = _I; q = np.flatnonzero((S[:, 0] < e) & (S[:, 2] > w) & (S[:, 1] < n) & (S[:, 3] > s))
    if len(q) > maxrg: return None
    for f in np.unique(F[q, 0]): meta(int(f))
    def one(i):
        f, g = F[i]
        for a in range(4):
            try: t = pq.ParquetFile(HF(*K[f]), metadata=meta(int(f))).read_row_group(int(g), columns=['geometry', 'class', 'subtype', 'bbox']); break
            except Exception: time.sleep(1.5)
        else: return None
        b = t.column('bbox').combine_chunks(); x0, y0, x1, y1 = [b.field(k).to_numpy() for k in ('xmin', 'ymin', 'xmax', 'ymax')]; c = t.column('class').to_pandas(); k = (x1 > w) & (x0 < e) & (y1 > s) & (y0 < n) & (t.column('subtype').to_pandas() == 'road').values; code = np.where(c.isin(PUBLIC), 1, np.where(c.isin(FARM), 2, 0)); k &= code > 0
        if not k.any(): return None
        g = shapely.from_wkb(t.column('geometry').to_pandas().values[k]); xy, ix = shapely.get_coordinates(g, return_index=True); same = ix[1:] == ix[:-1]; return np.column_stack([xy[:-1][same], xy[1:][same], code[k][ix[:-1][same]]])
    with cf.ThreadPoolExecutor(4) as ex: L = [r for r in ex.map(one, q) if r is not None]
    return np.concatenate(L) if L else np.zeros((0, 5))
def nearest(lon, lat, maxd=1000., step=25.):
    """azimuth (0-180), distance and class of the nearest road of any kind and of the nearest public road"""
    N = len(lon); out = np.full((N, 5), np.nan, 'f4')           # az_any, d_any, class_any, az_public, d_public
    c = np.floor(np.column_stack([lon, lat]) / .5).astype(int)
    for cell in np.unique(c, axis=0):
        m = np.flatnonzero((c == cell).all(1)); x, y = lon[m].astype(float), lat[m].astype(float); pad = .012; R = roads(x.min() - pad / max(np.cos(np.radians(np.abs(y).max())), .2), y.min() - pad, x.max() + pad / max(np.cos(np.radians(np.abs(y).max())), .2), y.max() + pad)
        if R is None or len(R) == 0: continue
        la0 = y.mean(); kx = 111320 * np.cos(np.radians(la0)); ky = 110574.; X = (R[:, [0, 2]] - x.mean()) * kx; Y = (R[:, [1, 3]] - la0) * ky; dx = X[:, 1] - X[:, 0]; dy = Y[:, 1] - Y[:, 0]; L = np.hypot(dx, dy); az = np.degrees(np.arctan2(dx, dy)) % 180; n = np.maximum(1, np.ceil(L / step).astype(int)); ii = np.repeat(np.arange(len(L)), n); t = (np.arange(len(ii)) - np.repeat(np.r_[0, np.cumsum(n)[:-1]], n) + .5) / n[ii]; P = np.column_stack([X[ii, 0] + dx[ii] * t, Y[ii, 0] + dy[ii] * t]); fx = np.column_stack([(x - x.mean()) * kx, (y - la0) * ky])
        for col, k in ((0, np.ones(len(ii), bool)), (3, R[ii, 4] == 1)):
            if not k.any(): continue
            j = np.flatnonzero(k); d, q = ssp.cKDTree(P[j]).query(fx, distance_upper_bound=maxd); g = np.isfinite(d); out[m[g], col] = az[ii[j[q[g]]]]; out[m[g], col + 1] = d[g]
            if col == 0: out[m[g], 2] = R[ii[j[q[g]]], 4]
    return out
