
# Is the weak pull of the slope a product of noise in the global elevation model? Repeat slope and aspect with the 10-m US elevation model (lidar based)
import sys; sys.path.insert(0, '.'); from ana import *; import rasterio, rasterio.windows, cv2, time, warnings; warnings.filterwarnings('ignore'); cv2.setNumThreads(1)
from agglib import country
ci = pd.read_csv(CACHE / 'ne/country_index.csv'); us = int(np.flatnonzero(ci.ADM0_A3 == 'USA')[0]) + 1; O = []; done = set(); t0 = time.time()
while time.time() - t0 < float(sys.argv[1]) * 3600:
    new = [p for p in sorted(glob.glob(str(CACHE / 'turn2025/z1*.npz'))) if p not in done]
    for p in new:
        done.add(p); d = np.load(p); lo, la = d['lon'].astype(float), d['lat'].astype(float); k = (country(lo, la) == us) & (la < 49.3)
        if k.sum() < 50: continue
        cell = np.floor(la).astype(int) * 1000 + np.floor(-lo).astype(int); S = np.full((len(lo), 2), np.nan)
        for c in np.unique(cell[k]):
            m = np.flatnonzero(k & (cell == c)); n, w = int(np.floor(la[m[0]])) + 1, int(np.floor(-lo[m[0]])) + 1; u = f'/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/n{n:02d}w{w:03d}/USGS_13_n{n:02d}w{w:03d}.tif'
            try:
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', GDAL_HTTP_MAX_RETRY='4', GDAL_HTTP_RETRY_DELAY='2'), rasterio.open(u) as r:
                    pad = .008; W = rasterio.windows.from_bounds(max(lo[m].min() - pad, r.bounds.left), max(la[m].min() - pad, r.bounds.bottom), min(lo[m].max() + pad, r.bounds.right), min(la[m].max() + pad, r.bounds.top), r.transform).round_offsets().round_lengths()
                    if W.width * W.height > 1.5e8: continue
                    z = r.read(1, window=W).astype('f4'); T = r.window_transform(W)
            except Exception as e: print(u[-20:], repr(e)[:120], flush=True); continue
            z = np.where(z < -1000, np.nanmedian(z), z); dy = -T.e * 110574; dx = T.a * 111320 * np.cos(np.radians(la[m].mean())); zs = cv2.GaussianBlur(z, (0, 0), sigmaX=45 / dx, sigmaY=45 / dy); i = np.clip(((la[m] - T.f) / T.e).astype(int), 1, z.shape[0] - 2); j = np.clip(((lo[m] - T.c) / T.a).astype(int), 1, z.shape[1] - 2); gx = (zs[i, j + 1] - zs[i, j - 1]) / (2 * dx); gy = -(zs[i + 1, j] - zs[i - 1, j]) / (2 * dy); S[m, 0] = np.hypot(gx, gy) * 100; S[m, 1] = np.degrees(np.arctan2(-gx, -gy)) % 360
        O.append(pd.DataFrame(dict(lon=lo, lat=la, dir=d['dir'], el=d['el'], area=d['area'], sc=d['sc'], dc=d['dc'], s3=S[:, 0], d3=S[:, 1], f=os.path.basename(p)[:12]))[k]); D = pd.concat(O); D.to_parquet(CACHE / 'dem3.parquet'); print(os.path.basename(p), k.sum(), np.isfinite(S[k, 0]).mean().round(2), flush=True)
    time.sleep(120)
