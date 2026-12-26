
# For a random sample of fields: soil loss (RUSLE P factor) and row length for 36 possible working directions of the SAME field,
# from the terrain at up to 30 points inside the field.
from censuslib import *

ND = 36                                   # directions 0, 5, ..., 175 degrees from north

@nb.njit(cache=True)
def inside(x, y, xy, a, b):
    c = False; j = b - 2
    for i in range(a, b - 1):
        xi, yi, xj, yj = xy[i, 0], xy[i, 1], xy[j, 0], xy[j, 1]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi) + xi): c = not c
        j = i
    return c

@nb.njit(cache=True)
def points(xy, ring, n, area, cen, target=30):
    """regular grid of about `target` points inside each polygon (spacing >= 12 m); at least the centroid"""
    P = np.empty((n * (target * 2 + 1), 2)); O = np.zeros(n + 1, np.int64); k = 0
    for p in range(n):
        a, b = ring[p], ring[p + 1]; h = max(np.sqrt(area[p] / target), 12.0)
        x0 = xy[a:b, 0].min(); x1 = xy[a:b, 0].max(); y0 = xy[a:b, 1].min(); y1 = xy[a:b, 1].max()
        hx = h / (111320.0 * np.cos(cen[p, 1] * np.pi / 180)); hy = h / 110574.0; s = k
        y = y0 + hy / 2
        while y < y1 and k - s < 2 * target:
            x = x0 + hx / 2
            while x < x1 and k - s < 2 * target:
                if inside(x, y, xy, a, b): P[k, 0] = x; P[k, 1] = y; k += 1
                x += hx
            y += hy
        if k == s: P[k, 0] = cen[p, 0]; P[k, 1] = cen[p, 1]; k += 1
        O[p + 1] = k
    return P[:k], O

@nb.njit(cache=True)
def widths(xy, ring, n, off):
    """extent across each of ND directions (off = extra angle added, per polygon)"""
    W = np.zeros((n, ND + 2), np.float32)
    for p in range(n):
        a, b = ring[p], ring[p + 1]; lon0, lat0 = xy[a, 0], xy[a, 1]; kx = 111320.0 * np.cos(lat0 * np.pi / 180); ky = 110574.0
        for j in range(ND + 2):
            t = (j * 5.0 if j < ND else off[p] + (90.0 if j == ND + 1 else 0.0)) * np.pi / 180; c = np.cos(t); s = np.sin(t); lo = 1e18; hi = -1e18
            for i in range(a, b):
                q = (xy[i, 0] - lon0) * kx * c - (xy[i, 1] - lat0) * ky * s
                if q < lo: lo = q
                if q > hi: hi = q
            W[p, j] = hi - lo
    return W

# AH537 Table 13: P for rows on the contour, at the middle of each slope class; and the slope length (m) up to which it holds
PX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 28., 100.]); PY = np.array([1., .6, .5, .5, .6, .7, .8, .9, 1., 1.])
LX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 100.]); LY = np.array([122., 122., 91., 61., 37., 24., 18., 15., 15.])

def sfac(s):                                  # RUSLE steepness factor, s in %
    th = np.arctan(s / 100); return np.where(s < 9, 10.8 * np.sin(th) + .03, 16.8 * np.sin(th) - .5)
def mexp(s):                                  # RUSLE slope-length exponent
    sn = np.sin(np.arctan(s / 100)); b = (sn / .0896) / (3 * np.maximum(sn, 1e-6) ** .8 + .56); return b / (1 + b)

@nb.njit(cache=True)
def pfield(O, s, d, W, Po, m, lc, lam, off, n):
    """soil-loss weighted P for ND directions + the present long side + the direction across it; two versions: AH537 value alone, and with the critical length"""
    R = np.zeros((n, ND + 2, 2), np.float32); A = np.zeros((n, 4), np.float32)
    for p in range(n):
        sw = 0.0; ss = 0.0; pc = 0.0; cx = 0.0; cy = 0.0; k = O[p + 1] - O[p]
        for i in range(O[p], O[p + 1]):
            w = W[i]; sw += w; ss += s[i]; pc += w * Po[i]; r = d[i] * np.pi / 180; cx += s[i] * np.cos(r); cy += s[i] * np.sin(r)
            f = min(1.0, (lc[i] / lam[p])) ** (m[i] + 1)
            for j in range(ND + 2):
                t = (j * 5.0 if j < ND else off[p] + (90.0 if j == ND + 1 else 0.0)); g = np.sqrt(abs(np.cos((t - d[i]) * np.pi / 180)))
                q = Po[i] + (1 - Po[i]) * g; R[p, j, 0] += w * q; R[p, j, 1] += w * (1 - (1 - q) * f)
        if sw > 0:
            for j in range(ND + 2): R[p, j, 0] /= sw; R[p, j, 1] /= sw
            pc /= sw
        A[p, 0] = ss / k; A[p, 1] = sw / k; A[p, 2] = pc; A[p, 3] = np.sqrt(cx * cx + cy * cy) / max(ss, 1e-9)
    return R, A

LAMCAP = 122.0
def turn_group(z, g, year=2025, amin=2000., smin=3., smax=40.):
    R, m, S = footer(z, year); t = pq.ParquetFile(HF(R.href, int(R.size_bytes)), metadata=m).read_row_group(int(g), columns=['geometry', 'metrics:area']); ar = t.column('metrics:area').to_numpy(); k = ar >= amin
    if not k.any(): return None
    xy, rr = from_wkb(t.column('geometry').to_pandas().values[k]); n = len(rr) - 1; o = geom(xy, rr, 0, n); ok = np.isfinite(o[:, 0]); dr = np.where(ok, direction(o), 0)
    sc = np.full((n, 5), np.nan, 'f4'); sc[ok] = slopes(o[ok, 1], o[ok, 2]); keep = ok & (sc[:, 0] >= smin * .6) & (sc[:, 0] < smax * 1.3)
    if not keep.any(): return None
    ix = np.flatnonzero(keep); L = rr[1:] - rr[:-1]; xs = np.concatenate([xy[rr[i]:rr[i + 1]] for i in ix]); rs = np.zeros(len(ix) + 1, 'i8'); np.cumsum(L[ix], out=rs[1:]); n = len(ix); o = o[ix]; dr = dr[ix]; sc = sc[ix]
    P, O = points(xs, rs, n, o[:, 0], o[:, 1:3]); q = slopes(P[:, 0], P[:, 1]); s = q[:, 0].astype('f8'); d = q[:, 1].astype('f8'); bad = ~np.isfinite(s); s[bad] = 0; d[bad] = 0
    w = widths(xs, rs, n, dr); ldn = spans(xs, rs, np.column_stack([np.where(np.isfinite(sc[:, 1]), sc[:, 1], 0)] * 3), n)[:, 0]; ld = o[:, 0] / np.maximum(ldn, 1.); lam = np.clip(ld, 5., LAMCAP)
    M = mexp(s); lamp = np.repeat(lam, np.diff(O)); We = sfac(s) * (lamp / 22.13) ** M; Rk, A = pfield(O, s, d, We, np.interp(s, PX, PY), M, np.interp(s, LX, LY), lam, dr, n)
    hs = (A[:, 0] >= smin) & (A[:, 0] < smax); ix = np.flatnonzero(hs); Lr = o[ix, 0][:, None] / np.maximum(w[ix], 1.)
    u2 = lambda v, f=1.: np.clip(np.round(v * f), 0, 65535).astype('u2')
    return dict(lon=o[ix, 1].astype('f4'), lat=o[ix, 2].astype('f4'), area=o[ix, 0].astype('f4'), el=o[ix, 4].astype('f4'), dir=dr[ix].astype('f4'), s=A[ix, 0], ls=A[ix, 1], pc=A[ix, 2], coh=A[ix, 3], sc=sc[ix, 0], dc=sc[ix, 1], ld=ld[ix].astype('f4'), npt=np.diff(O)[ix].astype('u1'), P=u2(Rk[ix], 1e4), L=u2(Lr, 1.))
