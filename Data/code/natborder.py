
# Field direction on either side of every land border: distance of each hillslope cropland field to the nearest border line
import numpy as np, pandas as pd, geopandas as gpd, shapely, scipy.spatial as ssp, pickle, os, glob, warnings
from pathlib import Path
from agglib import CACHE, load, cols, country
warnings.filterwarnings('ignore')
RE = 6371.0
def xyz(lon, lat): a = np.radians(np.asarray(lon, float)); b = np.radians(np.asarray(lat, float)); return RE * np.column_stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)])
def border_points(g, key, step=1.0):
    """points every `step` km on the shared borders of neighbouring polygons; g: GeoDataFrame in lon/lat"""
    out = []; geo = g.geometry.values; sidx = g.sindex; names = g[key].values
    for i in range(len(g)):
        for j in sidx.query(geo[i], predicate='intersects'):
            if j <= i: continue
            ln = shapely.intersection(shapely.boundary(geo[i]), shapely.boundary(geo[j]))
            if ln.is_empty: continue
            parts = [p for p in shapely.get_parts(ln) if p.geom_type in ('LineString', 'LinearRing')]
            if not parts: continue
            m = shapely.line_merge(shapely.multilinestrings(parts)); P = []; at = 0.
            for p in shapely.get_parts(m):
                c = shapely.get_coordinates(p); q = xyz(c[:, 0], c[:, 1]); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; L = d[-1]; t = np.arange(0, L, step) + min(step, L) / 2; t = t[t < L] if L > step else np.array([L / 2])
                P.append(np.column_stack([np.interp(t, d, c[:, 0]), np.interp(t, d, c[:, 1]), at + t])); at += L
            P = np.concatenate(P); out.append(pd.DataFrame(dict(lon=P[:, 0], lat=P[:, 1], pos=P[:, 2], a=names[i], b=names[j])))
    return pd.concat(out, ignore_index=True)
def assign(lon, lat, B, tree, G, maxkm=62., minkm=0.):
    """nearest border point within maxkm; keeps fields that lie in one of the two countries of that border"""
    d, ix = tree.query(xyz(lon, lat), distance_upper_bound=maxkm); k = np.flatnonzero(np.isfinite(d)); d = d[k]; ix = ix[k]; side = np.zeros(len(k), 'i1'); pr = B['pair'].values[ix]
    for p in np.unique(pr):
        m = np.flatnonzero(pr == p); a, b = B['a'].values[ix[m[0]]], B['b'].values[ix[m[0]]]; x, y = lon[k[m]].astype(float), lat[k[m]].astype(float)
        ina = shapely.contains_xy(G[a], x, y); side[m[ina]] = 1; r = np.flatnonzero(~ina)
        if len(r): inb = shapely.contains_xy(G[b], x[r], y[r]); side[m[r[inb]]] = 2
    ok = side > 0; return k[ok], d[ok], B['pos'].values[ix[ok]], pr[ok], side[ok]
def collect(files, B, G, smin=3., smax=20., el=1.5, amin=2000., maxkm=62.):
    tree = ssp.cKDTree(xyz(B.lon, B.lat)); O = []
    for f in files:
        E, W = load(f, smin=smin)
        if len(E) == 0: continue
        s, th, A, e, ar = cols(E); q = (s < smax) & (e >= el) & (ar >= amin) & ((W == 40) | (W == 0))
        if not q.any(): continue
        E, s, th, A, ar = E[q], s[q], th[q], A[q], ar[q]; k, d, pos, pr, side = assign(E['lon'], E['lat'], B, tree, G, maxkm)
        if len(k): O.append(np.rec.fromarrays([E['lon'][k], E['lat'][k], A[k].astype('f4'), th[k].astype('f4'), ar[k].astype('f4'), s[k].astype('f4'), (E['d45'][k] / 100.).astype('f4'), (E['az'][k] / 100.).astype('f4'), d.astype('f4'), pos.astype('f4'), pr.astype('i4'), side], names='lon,lat,A,th,area,s,dn,dir,d,pos,pair,side'))
    return pd.DataFrame(np.concatenate(O))
def jump(D, h=20., cut=0., w=None, seg=20.):
    """local linear jump in A at the border (country b minus country a), triangular weights, slope controls, errors clustered on 20-km stretches of the border"""
    x = np.where(D.side.values == 2, D.d.values, -D.d.values) - cut; k = np.abs(x) < h; x = x[k]; y = D.A.values[k].astype(float); t = (x > 0).astype(float); s = D.s.values[k].astype(float); W = 1 - np.abs(x) / h
    if w is not None: W = W * D[w].values[k] / D[w].values[k].mean()
    X = np.column_stack([np.ones(len(x)), t, x, x * t, s - 6, np.maximum(s - 8, 0)]); g = (D.pos.values[k] // seg).astype(int) * 1; XW = X * W[:, None]; M = np.linalg.pinv(XW.T @ X); b = M @ (XW.T @ y); e = (y - X @ b) * W
    U = np.zeros((g.max() + 1, X.shape[1]))
    for j in range(X.shape[1]): U[:, j] = np.bincount(g, X[:, j] * e, minlength=len(U))
    ng = (np.bincount(g) > 0).sum(); V = M @ (U.T @ U) @ M * ng / max(ng - 1, 1); return b[1], np.sqrt(V[1, 1]), int((t == 0).sum()), int((t == 1).sum()), ng
