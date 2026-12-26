
# Analysis functions shared by the notebook cells and the figure scripts
import numpy as np, pandas as pd, glob, os, time, gc
from pathlib import Path
CACHE = Path('.')
ang = lambda a, b: np.abs(((a - b + 90) % 180) - 90)                       # angle between two undirected lines, 0-90 degrees
c4 = lambda x: np.cos(4 * np.radians(x)).mean()                             # +1 parallel or perpendicular, 0 no relation, -1 diagonal

def prep(d, smin=3, smax=40, elm=1.5, use=('A',), crs=3035):
    """hillslope parcels of an official parcel map with angle to the contour (th), alignment A and metric coordinates"""
    import geopandas as gpd
    d = d[(d.s >= smin) & (d.s < smax) & (d.el >= elm) & d.use.isin(use)].copy(); d['th'] = 90 - ang(d.az, d.dn); d['A'] = np.cos(2 * np.radians(d.th)); g = gpd.GeoSeries(gpd.points_from_xy(d.lon, d.lat), crs=4326).to_crs(crs); d['x'] = g.x.values; d['y'] = g.y.values; return d
def near(d, other, km):
    import geopandas as gpd, shapely
    b = gpd.GeoSeries([other], crs=3035).buffer(km * 1000).iloc[0]; shapely.prepare(b); return d[shapely.contains_xy(b, d.x.values, d.y.values)]
def summ(d): return dict(n=len(d), A=round(float(d.A.mean()), 3), Aw=round(float(np.average(d.A, weights=d.area)), 3), down=round(float((d.th > 60).mean() * 100), 1), con=round(float((d.th < 30).mean() * 100), 1), ha=round(float(d.area.mean() / 1e4), 2), s=round(float(d.s.mean()), 2))

key = lambda lo, la: (np.asarray(lo).astype('f4').view('i4').astype('i8') << 32) ^ (np.asarray(la).astype('f4').view('i4').astype('i8') & 0xffffffff)
def axis(b, lon, lat):
    """long axis (degrees from north) of the sampled fields of one block, taken from the census file by their coordinates"""
    p = CACHE / f'census2025/{b[:8]}.npy'; out = np.full(len(lon), np.nan, 'f4')
    if not p.exists(): return out
    E = np.load(p, mmap_mode='r'); k = key(np.asarray(E['lon']), np.asarray(E['lat'])); o = np.argsort(k); q = key(lon, lat); j = np.minimum(np.searchsorted(k[o], q), len(o) - 1); hit = k[o][j] == q; out[hit] = np.asarray(E['az'])[o[j[hit]]] / 100.; return out
def loadroad():
    O = []
    for q in sorted(glob.glob(str(CACHE / 'road2025/*.npy'))):
        b = os.path.basename(q); d = np.load(CACHE / 'turn2025' / b.replace('.npy', '.npz')); r = np.load(q)
        if len(r) != len(d['lon']): continue
        z = axis(b, d['lon'], d['lat'])
        O.append(pd.DataFrame(dict(lon=d['lon'], lat=d['lat'], area=d['area'], el=d['el'], dir=z, edge=d['dir'], s=d['s'], sc=d['sc'], dn=d['dc'], ld=d['ld'], raz=r[:, 0], rd=r[:, 1], rc=r[:, 2], paz=r[:, 3], pdist=r[:, 4], f=b[:12])))
    O = pd.concat(O, ignore_index=True); return O[np.isfinite(O.dir)].reset_index(drop=True)
def roadstats(RD, smin=3, smax=40, elm=1.5):
    E = RD[(RD.el >= elm) & (RD.sc >= smin) & (RD.sc < smax)].copy(); E['dl'] = ang(E.dir, E.raz); E['th'] = 90 - ang(E.dir, E.dn); E['rho'] = 90 - ang(E.raz, E.dn); E['A'] = np.cos(2 * np.radians(E.th)); E['ha'] = E.area / 1e4; return E

R2C = ['raz', 'gap', 'rc', 'paz', 'pgap', 'L', 'C2', 'S2', 'C4', 'S4', 'Lp', 'C2p', 'S2p', 'C4p', 'S4p']      # roads measured from the edge of the field (job_road2.py)
def loadroad2():
    """every sampled field with its nearest road, measured from the edge of the polygon, and the road pieces within 30 m of that edge"""
    O = []
    for q in sorted(glob.glob(str(CACHE / 'road2b/*.npy'))):
        b = os.path.basename(q); d = np.load(CACHE / 'turn2025' / b.replace('.npy', '.npz')); r = np.load(q); z = axis(b, d['lon'], d['lat']); D = pd.DataFrame(dict(lon=d['lon'], lat=d['lat'], area=d['area'], el=d['el'], dir=z, s=d['s'], sc=d['sc'], dn=d['dc'], f=b[:-4])); D[R2C] = r; O.append(D)
    O = pd.concat(O, ignore_index=True); return O[np.isfinite(O.dir)].reset_index(drop=True)
def beside(D, pub='', lmin=30., rmin=.9):
    """fields with at least lmin metres of road within 30 m of their edge, all of it in one direction; direction of that road"""
    L, c, s = D['L' + pub], D['C2' + pub], D['S2' + pub]; k = (L >= lmin) & (np.hypot(c, s) >= rmin * L); return k.values, (np.degrees(np.arctan2(s, c)) / 2 % 180).values

def rd(c, pk=.5, folder='rowdir'):
    """rows seen in photos: angle to the contour (thr) and to the long side of the field (off)"""
    d = pd.read_pickle(CACHE / f'{folder}/{c}.pkl')
    if len(d) == 0 or 'r' not in d: return d
    d = d[(d.peak > pk) & d.r.notna()].copy(); d['thr'] = 90 - ang(d.r, d.dn); d['ths'] = 90 - ang(d.az, d.dn); d['Ar'] = np.cos(2 * np.radians(d.thr)); d['As'] = np.cos(2 * np.radians(d.ths)); d['off'] = ang(d.r, d.az); return d

SBN = [1, 3, 6, 10, 20]

def pairs(N, pn, cut=0., h=20., nmin=250, side=None):
    from natborder import jump
    Q = []
    for p, d in N.groupby('pair'):
        if side is None:
            x = np.where(d.side == 2, d.d, -d.d)
            if min(((x < 0) & (x > -h)).sum(), ((x > 0) & (x < h)).sum()) < nmin: continue
            j = jump(d, h=h); a, b = d[(d.side == 1) & (d.d < h)], d[(d.side == 2) & (d.d < h)]; Q.append((p, pn.a[p], pn.b[p], 0, len(a), len(b), a.A.mean(), b.A.mean(), j[0], j[1], j[4], a.area.mean() / 1e4, b.area.mean() / 1e4))
        else:
            for s in (1, 2):                                                  # placebo: a line `cut` km inside one country
                q = d[d.side == s].copy(); x = q.d.values - cut
                if min(((x < 0) & (x > -h)).sum(), ((x > 0) & (x < h)).sum()) < nmin: continue
                q['side'] = np.int8(2); j = jump(q, h=h, cut=cut); Q.append((p, pn.a[p], pn.b[p], s, (x < 0).sum(), (x > 0).sum(), np.nan, np.nan, j[0], j[1], j[4], np.nan, np.nan))
    Q = pd.DataFrame(Q, columns='pair a b side na nb Aa Ab jump se ncl haa hab'.split()); Q['t'] = Q.jump / Q.se; return Q

def rowsum(d, nm):
    """rows seen in photos against the long side of the field (elongation >= 1.5)"""
    e = d[d.el >= 1.5]; return dict(place=nm, n=len(e), within15=round(float((e.off < 15).mean()), 3), within30=round(float((e.off < 30).mean()), 3), across=round(float((e.off > 75).mean()), 3), A_rows=round(float(e.Ar.mean()), 3), se=round(float(e.Ar.std() / np.sqrt(len(e))), 3), A_side=round(float(e.As.mean()), 3), down=round(float((e.thr > 60).mean()), 3), con=round(float((e.thr < 30).mean()), 3), slope=round(float(e.s.mean()), 1), ha=round(float(e['area'].mean() / 1e4), 2))
