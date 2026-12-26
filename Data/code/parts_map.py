
# Figure 1: which way the world's hillslope fields run
import sys; sys.path.insert(0, '.'); from figstyle import *; from ana import *; import pickle, geopandas as gpd, shapely, pyproj, cv2
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm
R0 = 6378137.
def scene(axa, axb):
    S = np.load(CACHE / 'scene_atcz.npz'); px, ox, oy, kk = S['meta']; comp = np.load(CACHE / 'scene_comp.npy')[..., ::-1]; H, W = comp.shape[:2]; small = cv2.resize(comp, (1500, 1500), interpolation=cv2.INTER_AREA)
    topx = lambda lon, lat: ((np.radians(lon) * R0 - ox) / px, (oy - R0 * np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))) / px); axa.imshow(small, extent=(0, W, H, 0), interpolation='lanczos')
    cn = gpd.read_file(CACHE / 'ne/gisco_cntr_01m.geojson'); cn = cn[cn.CNTR_ID.isin(['AT', 'CZ'])].to_crs(3857).set_index('CNTR_ID').geometry; line = shapely.intersection(shapely.intersection(shapely.boundary(cn['AT']), shapely.buffer(cn['CZ'], 60)), shapely.box(ox, oy - H * px, ox + W * px, oy))
    def border(ax, **k):
        for p in shapely.get_parts(shapely.line_merge(line) if line.geom_type != 'LineString' else line):
            if p.geom_type == 'LineString': c = shapely.get_coordinates(p); ax.plot((c[:, 0] - ox) / px, (oy - c[:, 1]) / px, **k)
    D = np.load(CACHE / 'scene_dem.npz'); z = D['z']; T = D['T']; lo = T[2] + (np.arange(z.shape[1]) + .5) * T[0]; la = T[5] + (np.arange(z.shape[0]) + .5) * T[4]; X, Y = topx(lo, la); axb.contour(X, Y, z, levels=np.arange(180, 330, 5), colors='#A9A49B', linewidths=.25)
    q = pd.DataFrame(pd.read_pickle(CACHE / 'scene_parcels.pkl')); ex = q['crop:name'].astype(str).str.contains('BRACHE|GLÖZ|HECKE|RAIN|WIESE|WALD|WEIDE', case=False); q = q[(~ex) & (q['area'] >= 1500)]; hill = ((q.s >= 3) & (q.el >= 1.5)).values; V = [np.column_stack(topx(*shapely.get_coordinates(shapely.get_exterior_ring(a)).T)) for a in q.g]
    axb.add_collection(PolyCollection([v for v, h in zip(V, hill) if not h], facecolor='#F0F0F0', edgecolor='white', linewidth=.12)); norm = BoundaryNorm(np.arange(0, 91, 15), 256); cm = DIV.reversed(); axb.add_collection(PolyCollection([v for v, h in zip(V, hill) if h], array=q.th[hill].values, cmap=cm, norm=norm, edgecolor='white', linewidth=.12))
    for ax in (axa, axb): border(ax, color='white', lw=1.6); border(ax, color='black', lw=.7, dashes=(4, 2)); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_xticks([]); ax.set_yticks([]); [(s.set_visible(True), s.set_linewidth(.4)) for s in ax.spines.values()]
    bar = 1000 / (px * kk); axa.plot([W * .05, W * .05 + bar], [H * .955] * 2, color='white', lw=2, solid_capstyle='butt'); axa.text(W * .05 + bar / 2, H * .935, '1 km', color='white', ha='center', va='bottom', fontsize=6)
    import matplotlib.patheffects as pe
    for t, x, y in (('Czechia', .62, .30), ('Austria', .62, .62)): axa.text(W * x, H * y, t, color='white', fontsize=7, fontweight='bold', ha='center', path_effects=[pe.withStroke(linewidth=1.6, foreground='#222222')])
    axb.text(W * .30, H * .06, 'Czechia', fontsize=7, ha='center', bbox=dict(fc='white', ec='none', pad=.8, alpha=.85)); axb.text(W * .06, H * .955, 'Austria', fontsize=7, ha='left', bbox=dict(fc='white', ec='none', pad=.8, alpha=.85)); return norm, cm
PROJ = pyproj.Transformer.from_crs(4326, '+proj=eqearth +lon_0=0 +datum=WGS84', always_xy=True)
def world(ax, G, minha=200., lat0=-56, lat1=73, cell=.5):
    """map of alignment A in 0.5-degree cells; colour fades where little hillslope cropland was found"""
    k = int(cell / .25); g = G.reshape(720 // k, k, 1440 // k, k, G.shape[2]).sum((1, 3)); ny, nx = g.shape[:2]; ar = g[..., 1]; A = np.where(ar > 0, g[..., 3] / np.maximum(ar, 1), np.nan); ok = (ar / 1e4 >= minha) & (g[..., 0] >= 40); i, j = np.nonzero(ok); lat = 90 - i * cell; lon = -180 + j * cell
    c = [PROJ.transform(lon + a * cell, lat - b * cell) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]; V = np.stack([np.column_stack(q) for q in c], 1); land = gpd.read_file(f'zip://{CACHE}/ne/ne_50m_land.zip'); land = land.cx[-180:180, lat0:lat1]
    lands = []
    for q in shapely.get_parts(shapely.intersection(land.geometry.values, shapely.box(-180, lat0, 180, lat1))):
        if q.geom_type != 'Polygon' or q.area < .05: continue
        xy = shapely.get_coordinates(shapely.segmentize(q.exterior, 1.)); lands.append(np.column_stack(PROJ.transform(xy[:, 0], xy[:, 1])))
    ax.add_collection(PolyCollection(lands, facecolor='#F3F3F3', edgecolor='#B5B5B5', linewidth=.2, zorder=1)); bounds = np.round(np.arange(-1, 1.01, .2), 1); n = len(bounds) - 1; cols = ['#7A2716', '#9E3B25', '#C4593F', '#DB8A6E', '#EDC2B1', '#C4DAE1', '#8AB8C6', '#4A94AC', '#1F6F8B', '#0E4256']; cm = ListedColormap(cols); norm = BoundaryNorm(bounds, n)
    ax.add_collection(PolyCollection(V, array=A[ok], cmap=cm, norm=norm, edgecolor='face', linewidth=.05, zorder=2, rasterized=True)); x0, _ = PROJ.transform(-168, 0); x1, _ = PROJ.transform(180, 0); _, y0 = PROJ.transform(0, lat0); _, y1 = PROJ.transform(0, lat1); ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect('equal'); ax.axis('off'); return cm, norm, bounds, cols
