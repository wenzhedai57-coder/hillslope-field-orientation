"""Fetch local inputs required by the field census and optional erosion jobs.

Run from the directory containing country_grid.py. Downloaded pickles are never used.
Only locally derived DataFrames are serialized as caches.
"""
import argparse
import concurrent.futures
import hashlib
from http.client import IncompleteRead
import io
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
from urllib.request import Request, urlopen
from zipfile import ZipFile
import pandas as pd

ROOT=Path(__file__).resolve().parent
CORE={
    "ftw_index.parquet": ("https://data.source.coop/ftw/global-data-2e/index/vector.parquet",
        56848, "9c191524953e365a593a50b4d216cbaee43f9464d26a06de6ebac29bcdb50d4a"),
    "ne/ne_10m_admin_0_countries.zip": ("https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_0_countries.zip",
        4930492, "ce1ac7036499a0edd641fbc093cd209a98f96a49d2eca8480aaacad35138a7f6"),
    "ne/ne_10m_admin_1_states_provinces.zip": ("https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_1_states_provinces.zip",
        14909524, "efc59726337323058f9446210adc96673179cd344e053666ee3d28cb58ba2b05"),
    "ne/ne_50m_land.zip": ("https://naturalearth.s3.amazonaws.com/50m_physical/ne_50m_land.zip",
        457183, "0b8e670cf80dce9cbebe2a193bc44ba5602758c22e1fa603980553646d7ff162"),
    "ne/gisco_cntr_01m.geojson": ("https://gisco-services.ec.europa.eu/distribution/v2/countries/geojson/CNTR_RG_01M_2024_4326.geojson",
        58878461, "556a81995108778335b8551f0d8929e86dcbcaab206ba512ba12928eafce505f"),
}
SOIL={f"soil/{key}.tif": (
    f"https://files.isric.org/soilgrids/latest/data_aggregated/1000m/{key}/{key}_0-5cm_mean_1000.tif",size,None)
    for key,size in {"clay":191530251,"sand":198827692,"silt":194638176,"soc":224589956}.items()}
RAIN={"rfac/GloRESatE.zip": ("https://zenodo.org/records/11078865/files/GloRESatE.zip?download=1",
    17153758,"3e834f41018ab95d5289899713743b931067c881b777897521aba77b24e29432")}
CROPS="wheat barley rye oats buckwheat cerealnes maize sorghum millet fonio rice soybean".split()
CROP_URL="https://ndownloader.figshare.com/files/44950942"
CROP_SIZE=806855203
CROP_MEMBER="CROPGRIDSv1.08_NC_maps/CROPGRIDSv1.08_{}.nc"
UA={"User-Agent":"field-orientation-replication/1.0"}
PIN=Path("input_hashes.json")
EXPECTED=json.loads(PIN.read_text("utf8")) if PIN.exists() else {}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def check(p, expected=None):
    actual=digest(p)
    wanted=expected or EXPECTED.get(p.as_posix())
    if wanted and wanted!=actual:
        raise ValueError(f"Unexpected content for {p}. Compare source versions before proceeding.")
    return actual


def fetch(item):
    dest,(url,size,expected)=item
    p=Path(dest)
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():
        if p.stat().st_size!=size:
            raise ValueError(f"{dest} does not match expected length {size}")
        return dest,check(p,expected)
    tmp=p.with_suffix(p.suffix+".partial")
    print("Downloading",dest,flush=True)
    for attempt in range(3):
        try:
            if dest in SOIL:
                # Large ISRIC responses can time out. Resume at the last complete range.
                first=tmp.stat().st_size if tmp.exists() else 0
                if first>=size:
                    first=0
                with tmp.open("ab" if first else "wb") as out:
                    for offset in range(first,size,8*1024*1024):
                        stop=min(offset+8*1024*1024,size)-1
                        hdr=dict(UA,Range=f"bytes={offset}-{stop}")
                        with urlopen(Request(url,headers=hdr),timeout=75) as src:
                            if src.status!=206 or src.headers.get("Content-Range")!=f"bytes {offset}-{stop}/{size}":
                                raise OSError("Unexpected raster byte range")
                            content=src.read()
                        if len(content)!=stop+1-offset: raise OSError("Incomplete raster range")
                        out.write(content)
            else:
                with urlopen(Request(url,headers=UA),timeout=120) as src, tmp.open("wb") as out:
                    shutil.copyfileobj(src,out,1024*1024)
            if tmp.stat().st_size!=size:
                raise OSError(f"Expected {size} bytes for {dest}, received {tmp.stat().st_size}")
            sha=check(tmp,expected or EXPECTED.get(dest))
            tmp.replace(p)
            return dest,sha
        except (OSError,IncompleteRead):
            if attempt==2: raise
            time.sleep(2**attempt)


def extract(z,member,dest):
    p=Path(dest)
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists() and p.as_posix() in EXPECTED:
        return check(p)
    tmp=p.with_suffix(p.suffix+".partial")
    with z.open(member) as f, tmp.open("wb") as out:
        shutil.copyfileobj(f,out)
    sha=check(tmp,EXPECTED.get(p.as_posix()))
    tmp.replace(p)
    return sha


class CropArchive(io.RawIOBase):
    """Read selected ZIP members using validated HTTP byte ranges."""
    def __init__(self):
        super().__init__()
        self.pos=0
        self.offset=0
        self.buf=b""

    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.pos
    def seek(self,off,whence=0):
        pos={0:0,1:self.pos,2:CROP_SIZE}[whence]+off
        if pos<0: raise OSError("Invalid archive offset")
        self.pos=pos
        return pos
    def read(self,n=-1):
        end=CROP_SIZE if n<0 else min(CROP_SIZE,self.pos+n)
        if end<=self.pos:return b""
        if not self.offset<=self.pos<end<=self.offset+len(self.buf):
            start=max(0,min(self.pos,CROP_SIZE-65536))
            stop=min(max(end,start+2*1024*1024),CROP_SIZE)-1
            for attempt in range(3):
                try:
                    hdr=dict(UA,Range=f"bytes={start}-{stop}")
                    with urlopen(Request(CROP_URL,headers=hdr),timeout=120) as src:
                        if src.status!=206 or src.headers.get("Content-Range")!=f"bytes {start}-{stop}/{CROP_SIZE}":
                            raise OSError("Server did not return the requested crop archive range")
                        buf=src.read()
                    if len(buf)!=stop-start+1: raise OSError("Incomplete range")
                    self.offset,self.buf=start,buf
                    break
                except (OSError,IncompleteRead):
                    if attempt==2:raise
                    time.sleep(2**attempt)
        result=self.buf[self.pos-self.offset:end-self.offset]
        self.pos=end
        return result


def covariates(hashes):
    import netCDF4
    import rasterio
    rain="rfac/GloRESatE/GloRESatE.tif"
    with ZipFile("rfac/GloRESatE.zip") as z:
        hashes[rain]=extract(z,"GloRESatE/GloRESatE.tif",rain)
    with rasterio.open(rain) as f:
        if f.crs.to_epsg()!=4326 or f.shape!=(1800,3600): raise ValueError("Unexpected rainfall grid")
    grids=[]
    for n in SOIL:
        with rasterio.open(n) as f:grids.append((f.height,f.width,f.transform,f.crs))
    if any(g!=grids[0] for g in grids):
        raise ValueError("Soil layers are not aligned")
    names={CROP_MEMBER.format(c):"cropgrids/"+Path(CROP_MEMBER.format(c)).name for c in CROPS}
    if all(Path(d).is_file() and d in EXPECTED for d in names.values()):
        hashes.update({d:check(Path(d)) for d in names.values()})
    else:
        local = Path("cropgrids/CROPGRIDSv1.08_NC_maps.zip")
        if local.exists():
            with local.open("rb") as f:
                if hashlib.file_digest(f,"md5").hexdigest()!="2773d0b1f83518cf7a4e271a73e62a57":
                    raise ValueError("Unexpected CROPGRIDS archive. Use Figshare file 44950942.")
        with (local.open("rb") if local.exists() else CropArchive()) as rs, ZipFile(rs) as z:
            for key in sorted(names,key=lambda k:z.getinfo(k).header_offset):
                dest=names[key]
                print("Extracting",dest,flush=True)
                hashes[dest]=extract(z,key,dest)
    for n in names.values():
        with netCDF4.Dataset(n) as f:
            if f.variables["croparea"].shape!=(3600,7200):
                raise ValueError(f"Unexpected CROPGRIDS dimensions in {n}")


def core():
    import geopandas as gpd
    frame=pd.read_parquet("ftw_index.parquet")
    data=frame[frame.year==2025]
    if sorted(data.zone)!=list(range(1,61)) or int(data.n_parcels.sum())!=222161934:
        raise ValueError("FTW 2025 index differs from the study release")
    frame.to_pickle("ftw_index.pkl")
    print("FTW 2025",len(data),"zones,",int(data.n_parcels.sum()),"parcels",flush=True)
    states=gpd.read_file("zip://ne/ne_10m_admin_1_states_provinces.zip").to_crs(4326)
    for iso,key,file,n in [("USA","postal","us_states",51),("DEU","iso_3166_2","de_laender",16)]:
        sub=states[states.adm0_a3==iso].reset_index(drop=True)
        if len(sub)!=n or sub[key].nunique()!=n: raise ValueError("Check administrative units for "+iso)
        sub.to_pickle("ne/"+file+".pkl")
    for name in ["official","rowdir","rowmax","soil","cropgrids","rfac","ne"]:
        Path(name).mkdir(parents=True,exist_ok=True)
    subprocess.run([sys.executable,"country_grid.py"],check=True)


def main():
    if Path.cwd().resolve()!=ROOT:raise SystemExit("Run from the code directory")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--erosion",action="store_true",help="also fetch soil, crop and rainfall inputs")
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    files=dict(CORE)
    if args.erosion:files.update({**SOIL,**RAIN})
    with concurrent.futures.ThreadPoolExecutor(args.workers) as ex:
        hashes=dict(ex.map(fetch,files.items()))
    core()
    if args.erosion: covariates(hashes)
    Path("prepared_inputs.json").write_text(json.dumps({
        "python":platform.python_version(),"sha256":hashes},indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print("Input checks passed",len(hashes),"files",flush=True)


if __name__=="__main__":main()
