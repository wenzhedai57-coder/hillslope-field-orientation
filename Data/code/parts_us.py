
# Figure 2: survey lines decide which fields can follow the contour
import sys; sys.path.insert(0, '.'); from figstyle import *; from ana import *; import pickle, geopandas as gpd, shapely, pyproj, matplotlib as mpl
from matplotlib.collections import PolyCollection, LineCollection
SURV, METE = '#C28E0E', '#4C6A8D'                                    # land divided by the survey, land divided piece by piece
MB = set('ME NH VT MA RI CT NY NJ PA DE MD VA WV NC SC GA KY TN'.split())
def usmap(ax, W):
    """one dot for every field whose rows were read, coloured by the angle between its rows and the nearest compass direction"""
    P = pyproj.Transformer.from_crs(4326, 5070, always_xy=True); st = pd.read_pickle(CACHE / 'ne/us_states.pkl'); st = st[~st.postal.isin(['AK', 'HI'])]; polys = []; east = []
    for g, p in zip(st.geometry.values, st.postal):
        for q in shapely.get_parts(shapely.make_valid(g)):
            if q.geom_type == 'Polygon' and q.area > .02: xy = shapely.get_coordinates(shapely.segmentize(q.exterior, .3)); polys.append(np.column_stack(P.transform(xy[:, 0], xy[:, 1])))
        if p in MB: east.append(shapely.make_valid(g))
    ax.add_collection(PolyCollection(polys, facecolor='#F1F1F1', edgecolor='#C4C4C4', lw=.25, zorder=0)); d = W['dots'].sample(frac=1, random_state=1); x, y = P.transform(d.lon.values, d.lat.values); b = np.array([0, 5, 15, 45.]); cols = [SURV, '#E9D9A8', METE]; c = np.array(cols)[np.digitize(d.card, b[1:-1])]; ax.scatter(x, y, s=3.2, c=c, lw=0, alpha=.9, zorder=2, rasterized=True); u = shapely.union_all(shapely.buffer(east, .01))
    for q in shapely.get_parts(u):
        if q.geom_type == 'Polygon' and q.area > 1: xy = shapely.get_coordinates(shapely.segmentize(q.exterior, .2)); ax.plot(*P.transform(xy[:, 0], xy[:, 1]), color=INK, lw=.8, zorder=4)
    ax.set_aspect('equal'); ax.autoscale(); ax.axis('off'); return cols
def icon(ax, ang_):
    """hillslope seen from above: contour lines and the squares of the survey"""
    ax.set_xlim(-5, 5); ax.set_ylim(-3.2, 3.2); ax.axis('off'); clip = plt.Rectangle((-5, -3.2), 10, 6.4, fc='#F4F1EC', ec='none', zorder=0); ax.add_patch(clip); t = np.radians(ang_); u, n = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)])
    for y in np.arange(-2.6, 3, .87): ax.plot([-5, 5], [y, y], color='#B5AEA2', lw=.45, zorder=1)
    for k in np.arange(-4.5, 5, 3):
        for a, b in ((u, n), (n, u)): q = np.array([a * -9 + b * k, a * 9 + b * k]); ax.plot(q[:, 0], q[:, 1], color=SURV, lw=1.1, zorder=3, clip_path=clip, clip_on=True)
def vmd():
    """outline of Ohio and of the Virginia Military District between the Little Miami and the Scioto"""
    p = CACHE / 'vmd_outline.pkl'
    if p.exists(): return pickle.load(open(p, 'rb'))
    R = pickle.load(open(CACHE / 'river_Scioto_River.pkl', 'rb')); M = pickle.load(open(CACHE / 'river_Little_Miami_River.pkl', 'rb')); st = pd.read_pickle(CACHE / 'ne/us_states.pkl'); oh = st[st.postal == 'OH'].geometry.values[0]
    def lon(G): c = np.concatenate([shapely.get_coordinates(shapely.segmentize(g, .002)) for g in G]); return pd.Series(c[:, 0]).groupby(np.round(c[:, 1] * 50) / 50).median()
    e, w = lon(R), lon(M); top = w.index.max(); y = np.arange(38.3, 40.501, .02); W_ = np.where(y < w.index.min(), -86., np.where(y > top, w.iloc[-1] + (y - top) / (40.55 - top) * (-83.90 - w.iloc[-1]), np.interp(y, w.index, w.values))); E_ = np.interp(y, e.index, e.values); q = shapely.make_valid(shapely.polygons(np.column_stack([np.r_[W_, E_[::-1]], np.r_[y, y[::-1]]]))); q = shapely.intersection(q, oh); q = max(shapely.get_parts(q), key=lambda g: g.area); pickle.dump((oh, q), open(p, 'wb')); return oh, q
STEER = ((2001, 5.3), (2016, 58.4))                                    # share of the American corn area planted with satellite steering (USDA Economic Research Service)
