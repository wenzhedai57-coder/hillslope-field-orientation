
# Soil loss of the sampled hillslope fields as worked now, worked the other way, and worked in the best direction; and the extra field time
import numpy as np, pandas as pd, glob, os, rasterio, pyproj, netCDF4
from pathlib import Path
from agglib import CACHE, country
key = lambda lo, la: (lo.astype('f4').view('i4').astype('i8') << 32) ^ (la.astype('f4').view('i4').astype('i8') & 0xffffffff)
NG = {}
def ngroups():
    """number of row groups in each census chunk = sampling weight (one row group was drawn from each chunk)"""
    if NG: return NG
    from censuslib import footer, IV
    for z in sorted(IV[IV.year == 2025].zone.unique()):
        n = len(footer(int(z), 2025)[2]); [NG.__setitem__((int(z), k), min(24, n - i)) for k, i in enumerate(range(0, n, 24))]
    return NG
def load_turn(roads=True):
    ng = ngroups(); O = []; P = []; L = []
    for q in sorted(glob.glob(str(CACHE / 'turn2025/*.npz'))):
        b = os.path.basename(q)[:-4]; z, k = int(b[1:3]), int(b[4:8]); d = np.load(q); n = len(d['lon']); cf_, wf = CACHE / f'census2025/z{z:02d}_{k:04d}.npy', CACHE / f'census2025_wc/z{z:02d}_{k:04d}.npy'; wc = np.zeros(n, 'u1'); az = np.full(n, np.nan, 'f4')
        if cf_.exists():
            E = np.load(cf_, mmap_mode='r'); W = np.load(wf) if wf.exists() else np.zeros(len(E), 'u1'); kk = key(np.asarray(E['lon']), np.asarray(E['lat'])); o = np.argsort(kk); j = np.searchsorted(kk[o], key(d['lon'], d['lat'])); j = np.minimum(j, len(o) - 1); hit = kk[o][j] == key(d['lon'], d['lat']); wc = np.where(hit, W[o[j]], 0).astype('u1'); az = np.where(hit, np.asarray(E['az'])[o[j]] / 100., np.nan).astype('f4')
        f = pd.DataFrame({c: d[c] for c in ('lon', 'lat', 'area', 'el', 'dir', 's', 'ls', 'pc', 'coh', 'sc', 'dc', 'ld')}); f['wc'] = wc; f['az'] = az; f['w'] = ng[(z, k)]; f['blk'] = b
        r = CACHE / f'road2025/{b}.npy'
        if roads and r.exists():
            r = np.load(r)
            if len(r) == n: f['raz'], f['rd'], f['rc'] = r[:, 0], r[:, 1], r[:, 2]
        O.append(f); P.append(d['P']); L.append(d['L'])
    return pd.concat(O, ignore_index=True), np.concatenate(P), np.concatenate(L)
def sample(path, lon, lat, band=1, crs=None):
    with rasterio.open(path) as d:
        x, y = (lon, lat) if crs is None else pyproj.Transformer.from_crs(4326, crs, always_xy=True).transform(np.asarray(lon, float), np.asarray(lat, float)); T = d.transform; a = d.read(band); r = ((np.asarray(y) - T.f) / T.e).astype(int); c = ((np.asarray(x) - T.c) / T.a).astype(int); ok = (r >= 0) & (r < a.shape[0]) & (c >= 0) & (c < a.shape[1]); v = np.full(len(r), np.nan); v[ok] = a[r[ok], c[ok]]; return np.where((v == d.nodata) | (v <= -32000), np.nan, v)
IGH = '+proj=igh +lat_0=0 +lon_0=0 +datum=WGS84 +units=m +no_defs'
def kfac(lon, lat):
    """EPIC soil erodibility (t ha h / (ha MJ mm)) from SoilGrids 0-5 cm texture and organic carbon"""
    cl, sa, si, oc = [sample(CACHE / f'soil/{n}.tif', lon, lat, crs=CRS) for n in ('clay', 'sand', 'silt', 'soc')]; cl, sa, si = cl / 10, sa / 10, si / 10; oc = oc / 100
    sn = 1 - sa / 100; k = (.2 + .3 * np.exp(-.0256 * sa * (1 - si / 100))) * (si / (cl + si)) ** .3 * (1 - .25 * oc / (oc + np.exp(3.72 - 2.95 * oc))) * (1 - .7 * sn / (sn + np.exp(-5.51 + 22.9 * sn))); return .1317 * k
with rasterio.open(CACHE / 'soil/clay.tif') as _d: CRS = _d.crs
CV = dict(wheat=.20, barley=.21, rye=.20, oats=.20, buckwheat=.20, cerealnes=.20, maize=.38, sorghum=.38, millet=.38, fonio=.38, rice=.15, soybean=.28); COTH = .32     # Panagos et al. 2015, Table 1; other crops: value for pulses
_C = {}
def cfac(lon, lat):
    """Cover-management factor weighted by CROPGRIDS croparea for 12 crops. Use COTH only if the sum of their positive areas is zero."""
    if not _C:
        num = 0; den = 0
        # AUX is a reserved device name on Windows. Accept legacy layouts on POSIX.
        folder = CACHE / 'cropgrids'
        if not folder.is_dir() and os.name != 'nt': folder = CACHE / 'aux' / 'cg'
        for c, v in CV.items():
            with netCDF4.Dataset(folder / f'CROPGRIDSv1.08_{c}.nc') as d: a = np.ma.filled(d['croparea'][:], np.nan).astype('f4'); la = d['lat'][:].data
            a = np.where(a > 0, a, 0); a = a if la[0] > la[-1] else a[::-1]; num = num + a * v; den = den + a
        _C['c'] = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan)
    a = _C['c']; n, m = a.shape; r = np.clip(((90 - np.asarray(lat)) / 180 * n).astype(int), 0, n - 1); c = np.clip(((np.asarray(lon) + 180) / 360 * m).astype(int), 0, m - 1); v = a[r, c]; return np.where(np.isfinite(v), v, COTH)
def base(f):
    """soil loss without support practice, t/ha/yr"""
    f['R'] = sample(CACHE / 'rfac/GloRESatE/GloRESatE.tif', f.lon.values, f.lat.values); f['K'] = kfac(f.lon.values, f.lat.values); f['C'] = cfac(f.lon.values, f.lat.values); f['E1'] = f.R * f.K * f.C * f.ls; return f
