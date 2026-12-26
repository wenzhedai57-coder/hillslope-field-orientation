
# random hillslope crop fields of the USDA crop sequence boundaries, slope from small windows of the elevation model (the file is not sorted by place)
import sys; sys.path.insert(0, '.'); from officiallib import *; import rasterio.windows, warnings; warnings.filterwarnings('ignore')
c = 'us_usda_cropland'; u = f'{HB}{c}/latest/{c}.parquet'; n = int(urllib.request.urlopen(urllib.request.Request(u, headers=UA, method='HEAD'), timeout=60).headers['content-length']); m = pq.ParquetFile(HF(u, n)).metadata; nm = [m.schema.column(i).path for i in range(m.num_columns)]; geo = json.loads(m.metadata[b'geo'])['columns']['geometry']; crs = geo.get('crs'); crs = None if crs is None else __import__('pyproj').CRS.from_json_dict(crs); print(m.num_row_groups, nm[:20], None if crs is None else crs.to_string()[:40], flush=True)
rng = np.random.default_rng(3); O = []
for g in rng.choice(m.num_row_groups, 8, replace=False):
    d = pq.ParquetFile(HF(u, n), metadata=m).read_row_group(int(g), columns=['geometry'] + [x for x in ('crop:name', 'crop:code') if x in nm]).to_pandas(); d = d.sample(min(2500, len(d)), random_state=1).reset_index(drop=True); q = big(shapely.from_wkb(d.geometry.values)); ok = np.array([x is not None and x.geom_type == 'Polygon' and not x.is_empty for x in q]); q = q[ok]; d = d[ok].reset_index(drop=True)
    if crs is not None and not crs.is_geographic: q = gpd.GeoSeries(q, crs=crs).to_crs(4326).to_numpy(); q = np.array(q, dtype=object)
    xy, rr = rings(q); o = geom(xy, rr, 0, len(q)); D = pd.DataFrame(dict(lon=o[:, 1], lat=o[:, 2], area=o[:, 0], az=o[:, 3], dir=direction(o), el=o[:, 4])); D['ll'] = q; D['crop'] = d['crop:name'].astype(str).values if 'crop:name' in d else ''; O.append(D[np.isfinite(D.area) & (D.area >= 4000) & (D.area < 4e6)])
D = pd.concat(O, ignore_index=True); print(len(D), D.lon.min(), D.lon.max(), flush=True)
def slope1(a):
    lo, la = a; t = f"Copernicus_DSM_COG_10_{'N' if la >= 0 else 'S'}{abs(int(np.floor(la))):02d}_00_{'E' if lo >= 0 else 'W'}{abs(int(np.floor(lo))):03d}_00_DEM"
    for k in range(4):
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'), rasterio.open(f'/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/{t}/{t}.tif') as r:
                T = r.transform; i, j = int((la - T.f) / T.e), int((lo - T.c) / T.a); i0, j0 = max(0, i - 8), max(0, j - 10); w = rasterio.windows.Window(j0, i0, min(21, r.width - j0), min(17, r.height - i0)); z = r.read(1, window=w).astype('f4')
            dx = T.a * 111320 * np.cos(np.radians(la)); dy = -T.e * 110574; zs = cv2.GaussianBlur(z, (0, 0), sigmaX=45 / dx, sigmaY=45 / dy); a_, b_ = i - i0, j - j0
            if a_ < 1 or b_ < 1 or a_ > z.shape[0] - 2 or b_ > z.shape[1] - 2: return np.nan, np.nan
            gx = (zs[a_, b_ + 1] - zs[a_, b_ - 1]) / (2 * dx); gy = -(zs[a_ + 1, b_] - zs[a_ - 1, b_]) / (2 * dy); return np.hypot(gx, gy) * 100, np.degrees(np.arctan2(-gx, -gy)) % 360
        except Exception: time.sleep(1)
    return np.nan, np.nan
t = time.time()
with cf.ThreadPoolExecutor(12) as ex: S = np.array(list(ex.map(slope1, list(zip(D.lon, D.lat)))))
D['s'], D['dn'] = S[:, 0], S[:, 1]; D['use'] = 'A'; print('slopes', np.isfinite(S[:, 0]).mean(), 'hillslope', (D.s >= 3).mean(), round(time.time() - t), flush=True)
H = D[(D.s >= 3) & (D.s < 40)].reset_index(drop=True); H.to_pickle(CACHE / 'official/us_usda_cropland_smp.pkl'); D.drop(columns='ll').to_parquet(CACHE / 'official/us_usda_cropland.parquet'); print('done', len(H), flush=True)
