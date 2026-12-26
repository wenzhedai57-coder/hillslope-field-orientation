
# Figure 3: fields beside a road line up with it; the angle of the road to the hill decides which of them lie on the contour
import sys; sys.path.insert(0, '.'); from figstyle import *; from ana import *; import pickle
from matplotlib.patches import Polygon as MP
PX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 28., 100.]); PY = np.array([1., .6, .5, .5, .6, .7, .8, .9, 1., 1.]); SL = '#5A5A5A'
def band(ax, x, lo, hi, c, a=.18): ax.fill_between(x, lo, hi, color=c, alpha=a, lw=0, zorder=1)
def icon(ax, ang_):
    """a piece of hillslope seen from above: contour lines, a road, and fields parallel to the road"""
    ax.set_xlim(-5, 5); ax.set_ylim(-3.2, 3.2); ax.axis('off'); clip = plt.Rectangle((-5, -3.2), 10, 6.4, fc='#F4F1EC', ec='none', zorder=0); ax.add_patch(clip)
    for y in np.arange(-2.6, 3, .87): ax.plot([-5, 5], [y, y], color='#B5AEA2', lw=.45, zorder=1)
    t = np.radians(ang_); u, n = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)]); q = np.array([-9 * u, 9 * u]); ax.plot(q[:, 0], q[:, 1], color=ROAD, lw=1.7, zorder=5, clip_path=clip, clip_on=True)
    for side in (1, -1):
        for k in range(-3, 4):
            a, b = k * 3.3 + .15, k * 3.3 + 3.1; lo, hi = .42, 1.9; P = np.array([a * u + side * lo * n, b * u + side * lo * n, b * u + side * hi * n, a * u + side * hi * n]); p = MP(P, closed=True, fc=CONT if ang_ == 0 else DOWN, ec='white', lw=.5, alpha=.88, zorder=4); ax.add_patch(p); p.set_clip_path(clip)
RN = dict(us_rows='United States', cz='Czechia', at='Austria', hr='Croatia', de_th='Thuringia', de_by='Bavaria', de_he='Hesse', de_bw='Baden-Württ.', de_sax='Saxony', it_1='Italy (north)', pt='Portugal', es='Spain', be_wal='Wallonia', jp='Japan', si='Slovenia', fr='France'); MXN = {'Kahramanmaras-turkey-earthquake-23': 'Türkiye', 'Morocco-Earthquake-Sept-2023': 'Morocco', 'Brazil-Flooding-May24': 'Brazil (south)', 'southafrica-flooding22': 'South Africa'}
def clus(v, g):
    g = pd.factorize(g)[0]; n = np.bincount(g); y = np.bincount(g, v); m = y.sum() / n.sum(); G = len(n); return float(m), float(np.sqrt(((y - m * n) ** 2).sum() * G / max(G - 1, 1)) / n.sum()), int(n.sum())
def photorows():
    """every field with a row direction read from a photograph, with the roads around it"""
    O = []
    for fo, m in (('rowdir', RN), ('rowmax', MXN)):
        for c, nm in m.items():
            q = CACHE / f'{fo}/{c}_road2.pkl'
            if not q.exists(): continue
            d = pd.read_pickle(CACHE / f'{fo}/{c}.pkl').drop(columns=['ll']); t = pd.read_pickle(q); d = pd.concat([d, t.loc[d.index]], axis=1); d['place'] = nm; d['drawn'] = len(d); d['read'] = (d.peak > .5) & d.r.notna(); d['cl'] = nm + '_' + (d.grp.astype(str) if 'grp' in d else (np.floor(d.lon * 10).astype(int) * 10000 + np.floor(d.lat * 10).astype(int)).astype(str)); O.append(d)
    D = pd.concat(O, ignore_index=True); D['thr'] = 90 - ang(D.r, D.dn); D['rho'] = 90 - ang(D.raz, D.dn); D['r4'] = np.minimum(D.rho, 90 - D.rho); D['dr'] = ang(D.r, D.raz); return D
def rowstab(D=None):
    D = photorows() if D is None else D; O = []; sh = lambda x: (np.minimum(x, 90 - x) < 15) * 1.
    for nm, d in D.groupby('place', sort=False):
        a = d[d.read]; b = a[a.gap < 30]; f_, g_ = b[b.r4 < 15], b[b.r4 >= 30]; n5 = a[a.gap < 500]
        if min(len(f_), len(g_)) < 10: print('left out', nm, len(f_), len(g_)); continue
        F, G = clus((f_.thr < 15) * 1., f_.cl), clus((g_.thr < 15) * 1., g_.cl); rr, ss = clus(sh(n5.dr), n5.cl), clus(sh(n5.thr), n5.cl); br, bs = clus(sh(b.dr), b.cl), clus(sh(b.thr), b.cl); O.append(dict(name=nm, drawn=int(d.drawn.iloc[0]), nread=len(a), read=len(a) / len(d), n=len(b), nf=F[2], ng=G[2], fav=F[0], fav_se=F[1], dia=G[0], dia_se=G[1], n5=len(n5), road=rr[0], road_se=rr[1], slope=ss[0], slope_se=ss[1], broad=br[0], broad_se=br[1], bslope=bs[0], bslope_se=bs[1]))
    return sorted(O, key=lambda r: -(r['fav'] - r['dia']))
if __name__ == '__main__':
    rows = rowstab(); [print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]; draw(pickle.load(open(CACHE / 'fin_roads.pkl', 'rb')), rows, CACHE / 'fig3_draft.png', 300)
