"""Support routines for separate WorldCover sensitivity runs."""
from pathlib import Path
from hashlib import sha256
import csv
import numpy as np

MODES = ("overview40", "native40")
CODES = (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100)
SOURCE = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{}_Map.tif"

class WorldCoverFailure(RuntimeError):
    """A required WorldCover input could not be read or validated."""

def mode():
    root = Path(__file__).resolve().parent
    if root != Path.cwd().resolve():
        raise WorldCoverFailure("Run from the isolated generated code directory.")
    value = (root / "worldcover_mode.txt").read_text(encoding="utf8").strip()
    if value not in MODES:
        raise WorldCoverFailure("No strict WorldCover mode was selected.")
    return value

def read_mask(path, n):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing WorldCover mask {path}")
    m = np.load(path, allow_pickle=False)
    if m.dtype != np.uint8 or m.shape != (n,) or not np.isin(m, CODES).all():
        raise WorldCoverFailure(f"Invalid WorldCover mask {path}")
    return m

def _read(url, x, y, selected):
    import rasterio
    from rasterio.windows import Window
    options = {"overview_level": 1} if selected == "overview40" else {}
    expected = 9000 if selected == "overview40" else 36000
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
                      GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2", GDAL_HTTP_TIMEOUT="60"):
        with rasterio.open("/vsicurl/" + url, **options) as ds:
            if ds.width != expected or ds.height != expected or ds.count != 1:
                raise WorldCoverFailure(f"Unexpected WorldCover layer dimensions in {url}")
            T = ds.transform
            rr = np.clip(((y - T.f)/T.e).astype(int), 0, ds.height - 1)
            cc = np.clip(((x - T.c)/T.a).astype(int), 0, ds.width - 1)
            height, width = ds.block_shapes[0]
            tiles_across = (ds.width + width - 1)//width
            idx = (rr//height)*tiles_across + cc//width
            order = np.argsort(idx, kind="stable")
            ids, first = np.unique(idx[order], return_index=True)
            values = np.empty(len(x), dtype="u1")
            for num, k in zip(ids, np.split(order, first[1:])):
                y0, x0 = divmod(int(num), tiles_across)
                x0 *= width
                y0 *= height
                window = Window(x0, y0, min(width, ds.width - x0), min(height, ds.height - y0))
                a = ds.read(1, window=window)
                values[k] = a[rr[k]-y0, cc[k]-x0]
            if not np.isin(values, CODES).all():
                raise WorldCoverFailure(f"Unexpected class code in {url}")
            return values

def wclass(lon, lat):
    try:
        selected = mode()
        lon, lat = np.asarray(lon,dtype=float), np.asarray(lat,dtype=float)
        if lon.shape != lat.shape or lon.ndim != 1 or not (np.isfinite(lon).all() and np.isfinite(lat).all()):
            raise WorldCoverFailure("Invalid coordinate inputs")
        x0 = (lon//3*3).astype(int)
        y0 = (lat//3*3).astype(int)
        result = np.empty(len(lon), dtype="u1")
        for y, x in sorted(set(zip(y0.tolist(),x0.tolist()))):
            tile = f"{'N' if y>=0 else 'S'}{abs(y):02d}{'E' if x>=0 else 'W'}{abs(x):03d}"
            k = (x0==x)&(y0==y)
            result[k] = _read(SOURCE.format(tile),lon[k],lat[k],selected)
        return result
    except WorldCoverFailure:
        raise
    except Exception as exc:
        raise WorldCoverFailure(f"WorldCover read failed for {locals().get('tile', 'unspecified tile')}. {exc}") from exc

def digest(path):
    h=sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1<<20),b""): h.update(chunk)
    return h.hexdigest()

def run(year, verify=False):
    """Make (or verify) a mask for each existing census chunk after census completion."""
    selected=mode()
    source=Path(f"census{int(year)}")
    out=Path(f"census{int(year)}_wc")
    manifest=Path(f"worldcover_counts_{int(year)}.csv")
    files=sorted(source.glob("*.npy"))
    if not files: raise FileNotFoundError(f"No census files in {source}")
    if verify and not manifest.is_file(): raise FileNotFoundError(manifest)
    out.mkdir(exist_ok=True)
    rows=[]
    for src in files:
        data=np.load(src,allow_pickle=False)
        target=out/src.name
        k=(data["s45"]>=200)&(data["s45"]<65000)
        if not verify:
            mask=np.zeros(len(data),"u1")
            mask[k]=wclass(data["lon"][k],data["lat"][k])
            tmp=target.with_suffix(".part")
            with tmp.open("wb") as f: np.save(f,mask,allow_pickle=False)
            tmp.replace(target)
        m=read_mask(target,len(data))
        if (m[~k]!=0).any():
            raise WorldCoverFailure(f"Nonzero mask for an unscreened record in {src}")
        rows.append(dict(mode=selected,chunk=src.name,total=len(data),screened=int(k.sum()),
                         zero_screened=int((k&(m==0)).sum()),cropland=int((m==40).sum()),
                         source_sha256=digest(src),mask_sha256=digest(target)))
        if len(rows)%10==0: print("Checked chunks",len(rows),flush=True)
    if {p.name for p in out.glob("*.npy")}!={p.name for p in files}:
        raise WorldCoverFailure("The mask and census file lists differ")
    if verify:
        with manifest.open(encoding="utf8",newline="") as f: expected=list(csv.DictReader(f))
        if expected!=[{k:str(v) for k,v in row.items()} for row in rows]:
            raise WorldCoverFailure("Census inputs or masks differ from the strict run manifest")
    else:
        with manifest.open("w",encoding="utf8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    print(selected,"chunks",len(rows),"screened",sum(r["screened"] for r in rows),
          "excluded zero classes",sum(r["zero_screened"] for r in rows),flush=True)

