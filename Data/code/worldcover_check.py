"""Read WorldCover v200 native pixels and overview index 1 at released coordinates.

Run inside Data/code in the full data release. Requires pandas, numpy and requests.
Usage: python worldcover_check.py [--workers 8] [--cache PATH]
Only already released records can be screened. This check does not add omitted
fields, estimate global mask accuracy, or reconstruct historical missing-tile flags.
"""
from pathlib import Path
import argparse
import concurrent.futures as futures
import hashlib
import struct
import threading
import time
import zlib
import requests
import numpy as np
import pandas as pd

TABLES = {
    "US": ("field_data/united_states_rows.csv", 5),
    "paths": ("figure_data/Table3_fields.csv", 5),
    "soil": ("field_data/soil_loss_by_field.csv", 4),
    "roads": ("field_data/fields_and_roads.csv", 4),
}
SOURCE="https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{}_Map.tif"
thread=threading.local()
def fetch(url,start,stop):
    if not hasattr(thread,"http"):
        thread.http=requests.Session()
    for attempt in range(5):
        try:
            with thread.http.get(url,headers={"Range":f"bytes={start}-{stop-1}"},timeout=(12,30),stream=True) as r:
                r.raise_for_status()
                if r.status_code!=206 or not r.headers.get("Content-Range","").startswith(f"bytes {start}-{stop-1}/"):
                    raise ValueError("Server did not honor byte range")
                b=r.content
                if len(b)!=stop-start: raise ValueError("Short read")
                return b
        except (ValueError,requests.RequestException) as exc:
            if attempt==4 or (getattr(exc,"response",None) is not None and exc.response.status_code==404):
                raise
            time.sleep(1+attempt)
def metadata(buf):
    # ESA WorldCover 2021 v200 uses standard little-endian tiled TIFF with
    # unpredicted 8-bit palette indexes, one band, DEFLATE compression.
    if buf[:4]!=b'II*\0': raise ValueError("Unexpected TIFF header")
    p=struct.unpack_from("<I",buf,4)[0]
    result={}
    for _ in range(3):
        n=struct.unpack_from("<H",buf,p)[0];p+=2
        tags={}
        for j in range(n):
            code,typ,count,value=struct.unpack_from("<HHII",buf,p+j*12)
            if code in (324,325):
                value=np.frombuffer(buf,{3:"<u2",4:"<u4"}[typ],count,value).astype("i8")
            elif code in (33550,33922):
                value=np.frombuffer(buf,"<f8",count,value).copy()
            tags[code]=value
        p=struct.unpack_from("<I",buf,p+n*12)[0]
        if not (tags[256]==tags[257] and tags[258]==8 and tags[259]==8 and tags[277]==1 and tags.get(317,1)==1 and tags[322]==tags[323]==1024):
            raise ValueError("Unsupported WorldCover layout")
        result[tags[256]]=tags
    if list(result)!=[36000,18000,9000]:
        raise ValueError("Expected native, first and second overview")
    return result

def sample(url,meta,width,x,y,eps):
    # For a rounded centroid, test each cell intersecting the rounding box.
    # At 4 and 5 decimal places that box is narrower than two native pixels.
    # The centre and the two edges along each axis enumerate all those cells.
    r=3./width
    cols=np.clip(((x[:,None]+eps[:,None]*np.array([0,-1,1]))/r).astype(int),0,width-1)
    rows=np.clip(((y[:,None]+eps[:,None]*np.array([0,-1,1]))/r).astype(int),0,width-1)
    keys=((rows[:,:,None]//1024)*((width+1023)//1024)+cols[:,None,:]//1024).ravel()
    ij=(((rows[:,:,None]%1024)*1024)+cols[:,None,:]%1024).ravel()
    order=np.argsort(keys,kind="stable")
    idx,first=np.unique(keys[order],return_index=True)
    groups=np.split(order,first[1:])
    T=meta[width];offsets=T[324];sizes=T[325]
    batches=[]
    for k,g in zip(idx,groups):
        st=int(offsets[k]);sz=int(sizes[k])
        if sz==0:
            continue
        if not batches or st-batches[-1][1]>2048 or st+sz-batches[-1][0]>1_000_000:
            batches.append([st,st+sz,[(st,sz,g)]])
        else:
            batches[-1][1]=st+sz
            batches[-1][2].append((st,sz,g))
    value=np.zeros(len(order),"u1")
    for st,stop,blocks in batches:
        raw=fetch(url,st,stop)
        for off,size,ids in blocks:
            pixel=np.frombuffer(zlib.decompress(raw[off-st:off-st+size]),"u1")
            if pixel.size!=1024**2: raise ValueError("Unexpected decompressed size")
            value[ids]=pixel[ij[ids]]
    values=value.reshape(-1,9)
    return np.stack([values[:,0],(values==40).all(1)],axis=1),len(batches),sum(b[1]-b[0] for b in batches)

def one(key,ids,xy,cache):
    lo,la=map(int,key)
    t=f"{'N' if la>=0 else 'S'}{abs(la):02d}{'E' if lo>=0 else 'W'}{abs(lo):03d}"
    url=SOURCE.format(t)
    x,y,eps=xy[ids].T
    tag=hashlib.sha256(xy[ids].astype("<f8").tobytes()).hexdigest()[:16]
    filename=cache/f"{t}_{tag}.npy"
    if filename.exists():
        data=np.load(filename,allow_pickle=False)
        if data.shape==(len(ids),4):return t,ids,data,0,0
    meta=metadata(fetch(url,0,32768))
    if not np.allclose(meta[36000][33922][3:5],[lo,la+3]) or not np.allclose(meta[36000][33550][:2],[1/12000]*2):
        raise ValueError("Unexpected georeferencing")
    X=x-lo;Y=la+3-y
    cross_tile=(X<=eps)|(X>=3-eps)|(Y<=eps)|(Y>=3-eps)
    a,na,sa=sample(url,meta,9000,X,Y,eps)
    b,nb,sb=sample(url,meta,36000,X,Y,eps)
    W=np.column_stack([a,b])
    # Never count a near-seam point as stable without checking its neighbor.
    W[cross_tile,1]=0; W[cross_tile,3]=0
    np.save(filename,W,allow_pickle=False)
    return t,ids,W,1+na+nb,32768+sa+sb

def main():
    root=Path(__file__).resolve().parent.parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=root)
    p.add_argument("--cache",type=Path,default=Path("wc_sensitivity_cache"))
    p.add_argument("--out",type=Path)
    p.add_argument("--workers",type=int,default=8)
    args=p.parse_args()
    out=args.out or args.data/"worldcover"
    args.cache.mkdir(exist_ok=True,parents=True)
    out.mkdir(exist_ok=True,parents=True)
    frames=[]
    stamps={}
    for name,(file,places) in TABLES.items():
        f=args.data/file
        if not f.exists() and (f.parent/(f.name+".gz")).exists():f=f.parent/(f.name+".gz")
        d=pd.read_csv(f,usecols=["lon","lat"],float_precision="round_trip")[["lon","lat"]]
        stamps[name]=(len(d),hashlib.sha256(d.to_numpy(dtype="<f8",copy=True).tobytes()).hexdigest())
        frames.append(d.assign(eps=0.5*10**(-places)+1e-12))
    q=pd.concat(frames,ignore_index=True)
    xy=q.to_numpy(dtype="f8")
    slots=q.groupby([(q.lon//3)*3,(q.lat//3)*3],sort=True).indices
    early=len(frames[0])+len(frames[1])
    # Prioritize tiles represented in the US and field-layout tables.
    jobs=sorted(slots.items(),key=lambda a:(a[1].min()>=len(frames[0]),a[1].min()>=early,-len(a[1])))
    result=np.full((len(q),4),255,"u1")
    n=mb=count=0
    start=time.time()
    errs=[]
    print("Tiles",len(jobs),"records",len(q),flush=True)
    with futures.ThreadPoolExecutor(args.workers) as workers:
        results={workers.submit(one,k,i,xy,args.cache):k for k,i in jobs}
        for j,future in enumerate(futures.as_completed(results),1):
            try:
                t,i,v,requests_made,bytes_read=future.result()
                result[i]=v;count+=len(i);n+=requests_made;mb+=bytes_read/1e6
            except Exception as error:
                errs.append(results[future]);print("ERROR",errs[-1],repr(error),flush=True)
            if j%10==0 or j==len(jobs):
                print(f"{j}/{len(jobs)} {count} rows {n} requests {mb:.1f} MB {time.time()-start:.1f} s, errors {len(errs)}",flush=True)
    if errs:raise RuntimeError("Retry with same cache. Failed tiles: "+str(errs))
    if (result==255).any():raise RuntimeError("Incomplete result")
    pos=0
    for name,(length,sha) in stamps.items():
        frame=pd.DataFrame(result[pos:pos+length],columns=["overview","overview_stable40","native","native_stable40"])
        print(name,length,frame.mean().values,flush=True)
        frame.to_csv(out/f"{name}_mask.csv.gz",index=False,compression={"method":"gzip","mtime":0},lineterminator="\n")
        pos+=length
    pd.DataFrame([(k,*v) for k,v in stamps.items()],columns=["source","rows","coordinate_sha256"]).to_csv(out/"coordinate_checksums.csv",index=False)
if __name__=="__main__":main()

