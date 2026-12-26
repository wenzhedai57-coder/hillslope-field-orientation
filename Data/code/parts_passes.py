
# Figure 4: what the direction of fields costs, and what rows on the contour would save
import sys; sys.path.insert(0, '.'); from figstyle import *; from ana import *; import pickle, shapely, matplotlib.patheffects as pe
from scipy.ndimage import distance_transform_edt, gaussian_filter, zoom
PX = np.array([0., 1.5, 4., 7., 10.5, 14.5, 18.5, 23., 28., 100.]); PY = np.array([1., .6, .5, .5, .6, .7, .8, .9, 1., 1.])     # contour P factor of the handbook by slope
def band(ax, x, lo, hi, c, a=.18): ax.fill_between(x, lo, hi, color=c, alpha=a, lw=0, zorder=1)
def field(idx, m=5.):
    """one field of the scene on a metric grid: polygon, elevation, slope and the soil-loss factor for rows along the long side and on the contour"""
    q = pd.DataFrame(pd.read_pickle(CACHE / 'scene_parcels.pkl')).loc[idx]; D = np.load(CACHE / 'scene_dem.npz'); z, T = D['z'].astype(float), D['T']; k = np.cos(np.radians(q.lat)); lo0, la0 = q.lon, q.lat; X = lambda lo: (lo - lo0) * 111320 * k; Y = lambda la: (la - la0) * 110570; g = shapely.transform(q.g, lambda c: np.column_stack([X(c[:, 0]), Y(c[:, 1])])); x0, y0, x1, y1 = g.bounds; p = 60; xs = np.arange(x0 - p, x1 + p, m); ys = np.arange(y1 + p, y0 - p, -m); lon = lo0 + xs / (111320 * k); lat = la0 + ys / 110570
    from scipy.ndimage import map_coordinates; ci = (lon - T[2]) / T[0] - .5; ri = (lat - T[5]) / T[4] - .5; RI, CI_ = np.meshgrid(ri, ci, indexing='ij'); Z = gaussian_filter(map_coordinates(z, [RI, CI_], order=3, mode='nearest'), 25 / m); gy, gx = np.gradient(Z, -m, m); s = np.hypot(gx, gy) * 100; dn = np.degrees(np.arctan2(-gx, -gy)) % 360; ins = shapely.contains_xy(g, *np.meshgrid(xs, ys)); pc = np.interp(s, PX, PY); a = ang(q.dir, dn); off = 90 - a; P = pc + (1 - pc) * np.sqrt(np.abs(np.sin(np.radians(off)))); w = (s / 9) ** 1.2 * ins; return dict(g=g, xs=xs, ys=ys, Z=Z, ins=ins, s=s, now=(P * w).sum() / w.sum(), con=(pc * w).sum() / w.sum(), q=q)
def passes(F, w=9., strip=4.5):
    """pass coordinate of every grid cell and soil-loss factor of a layout that starts anew below each grass strip; strips at the critical length of the slope"""
    import contourpy; from scipy.spatial import cKDTree; from turnlib import LX, LY; xs, ys, Z, ins = F['xs'], F['ys'], F['Z'], F['ins']; g = F['g']; XX, YY = np.meshgrid(xs, ys); s = F['s']; sm = float(s[ins].mean()); dz = float(np.interp(sm, LX, LY)) * sm / 100; zt, zb = np.percentile(Z[ins], [99, 1]); lev = [zt - dz * k for k in range(1, 99) if zt - dz * k > zb + .15 * dz]; cg = contourpy.contour_generator(xs, ys[::-1], Z[::-1]); coord, az, zone, lines = np.full(Z.shape, np.nan), np.zeros(Z.shape), np.full(Z.shape, -1), []; k = np.clip((Z[..., None] <= np.array(lev)).sum(-1) - 1, 0, len(lev) - 1)
    for e, l in enumerate(lev):
        P_, T_ = [], []
        for q in cg.lines(l):
            d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; u = np.arange(0, d[-1], 1.); q = np.column_stack([np.interp(u, d, q[:, 0]), np.interp(u, d, q[:, 1])])
            if len(q) < 12 or not shapely.contains_xy(g, q[:, 0], q[:, 1]).any(): continue
            r = np.pad(q, ((5, 5), (0, 0)), mode='edge'); t = r[10:] - r[:-10]; P_.append(q); T_.append(np.arctan2(t[:, 1], t[:, 0])); lines.append(q)
        if not P_: continue
        P_, T_ = np.concatenate(P_), np.concatenate(T_); m = k == e; dd, ix = cKDTree(P_).query(np.column_stack([XX[m], YY[m]])); up = Z[m] > l; coord[m] = np.where(up, dd, dd - strip) / w; az[m] = T_[ix]; zone[m] = e * 2 + up
    gy, gx = np.gradient(Z, ys, xs); con = np.arctan2(gy, gx) + np.pi / 2; pc = np.interp(s, PX, PY); Pp = pc + (1 - pc) * np.sqrt(np.abs(np.sin(az - con))); W = (s / 9) ** 1.2 * (ins & (coord >= 0)); return dict(coord=coord, zone=zone, lines=lines, path=float((Pp * W).sum() / W.sum()), n=len(lev))
def rows(ax, F, mode, gap=2):
    g, xs, ys, Z = F['g'], F['xs'], F['ys'], F['Z']; XX, YY = np.meshgrid(xs, ys); clip = plt.Polygon(shapely.get_coordinates(g.exterior), closed=True, transform=ax.transData, fc='none', ec='none'); ax.add_patch(clip); lv = np.arange(np.floor(Z.min()), Z.max(), 2.); ax.contour(XX, YY, Z, levels=lv, colors='#B8B1A6', linewidths=.35, zorder=1); ax.add_patch(plt.Polygon(shapely.get_coordinates(g.exterior), closed=True, fc='#F7F4EE', ec='none', zorder=2))
    def put(f, c):
        cs = ax.contour(XX, YY, f, levels=np.arange(-80, 80) * gap + gap / 2, colors=c, linewidths=.55, zorder=3, negative_linestyles='solid')
        try: cs.set_clip_path(clip)
        except Exception: [q.set_clip_path(clip) for q in cs.collections]
    if mode == 'now': t = np.radians(F['q'].dir); put((XX * np.cos(t) - YY * np.sin(t)) / 9., DOWN)
    else:
        L = F['pass']; [put(np.where((L['zone'] == z) & (L['coord'] >= 0), L['coord'], np.nan), CONT) for z in np.unique(L['zone'][L['zone'] >= 0])]
        for q in L['lines']: l_, = ax.plot(q[:, 0], q[:, 1], color='#5E9E4B', lw=1.2, zorder=4); l_.set_clip_path(clip)
    ax.add_patch(plt.Polygon(shapely.get_coordinates(g.exterior), closed=True, fc='none', ec=INK, lw=.8, zorder=5)); x0, y0, x1, y1 = g.bounds; ax.set_xlim(x0 - 45, x1 + 45); ax.set_ylim(y0 - 45, y1 + 45); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
