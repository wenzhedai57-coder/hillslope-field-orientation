"""Run an online end-to-end check of a single 2025 FTW row group.
This check does not write to the census. It verifies the centroid mask at two resolutions.
"""
import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from censuslib import footer, rowgroup
from agglib import country
from wclib import wclass


def native(lon, lat):
    """Read only the blocks of the native raster containing our query points."""
    codes = np.zeros(len(lon), dtype="uint8")
    tiles = np.column_stack((np.floor(lat / 3) * 3, np.floor(lon / 3) * 3)).astype(int)
    for la, lo in np.unique(tiles, axis=0):
        key = f"{'N' if la >= 0 else 'S'}{abs(la):02d}{'E' if lo >= 0 else 'W'}{abs(lo):03d}"
        use = (tiles == (la, lo)).all(axis=1)
        url = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_" + key + "_Map.tif"
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            with rasterio.open("/vsicurl/" + url) as raster:
                if (raster.width, raster.height) != (36000,36000):
                    raise RuntimeError("Unexpected native raster dimensions")
                codes[use] = [val[0] for val in raster.sample(zip(lon[use],lat[use]))]
    return codes


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--zone", type=int, default=33)
    p.add_argument("--group", type=int, default=432)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    entry, meta, bbox = footer(args.zone, 2025)
    if not 0 <= args.group < len(bbox):
        raise ValueError("No such row group")
    print(entry.href, meta.row_group(args.group).num_rows, flush=True)
    d = rowgroup(args.zone, args.group, 2025)
    if not len(d) or (d['s45']==65535).any():
        raise RuntimeError("No usable fields or missing DEM heights")
    print("Geometry and slope complete", len(d), flush=True)
    e = d[(d["s45"] >= 300) & (d["s45"] < 4000)]
    if not len(e):
        raise ValueError("No fields on hillslopes in this group")
    lon,lat=e['lon'].astype(float),e['lat'].astype(float)
    nc=country(lon,lat)
    if (nc==0).any():
        raise RuntimeError("Some centroids were not assigned a country. Check the country grid.")
    ov = wclass(lon,lat)
    print("Study mask complete",len(ov),int((ov==40).sum()), flush=True)
    hi = native(lon,lat)
    if (ov==0).any() or (hi==0).any():
        raise RuntimeError("Unclassified or missing WorldCover data")
    report = dict(year=2025, zone=args.zone, row_group=args.group,
                  source_parcels=meta.row_group(args.group).num_rows,
                  area_screened_geometry=len(d), hillslope_fields=len(e),
                  admin0_codes=sorted(pd.read_csv("ne/country_index.csv").ADM0_A3.iloc[np.unique(nc)-1].tolist()),
                  study_cropland=int((ov==40).sum()), native_cropland=int((hi==40).sum()),
                  only_study=int(((ov==40)&(hi!=40)).sum()), only_native=int(((ov!=40)&(hi==40)).sum()))
    for key,codes in [("study",ov),("native",hi)]:
        q=e[(e["el"]>=150)&(codes==40)]
        if not len(q):
            raise RuntimeError("No elongated cropland fields")
        th=np.abs(((q["az"].astype(float)-q["d45"].astype(float))/100)%180-90)
        wt=q["area"].astype(float)
        report[key+"_axis_count"]=len(q)
        report[key+"_axis_area_ha"]=float(wt.sum()/10000)
        report[key+"_A"]=float(np.average(np.cos(np.deg2rad(2*th)),weights=wt))
        report[key+"_within30_fraction"]=float(np.average(th<30,weights=wt))
    txt=json.dumps(report,indent=2,allow_nan=False)
    print(txt)
    if args.output:
        args.output.write_text(txt+"\n",encoding="utf8")


if __name__ == "__main__":
    main()
