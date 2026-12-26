"""Generate an independent code directory for a repeat run from source inputs.

Example for a new directory outside this code tree:
python worldcover_mode.py native40 ../run_native40
"""
from pathlib import Path
import argparse
import re

MASK_FILTERS = (
    "fin_census.py", "fin_country_se.py", "fin_edge.py", "fin_grid.py", "fin_mask.py",
    "fin_us.py", "fin_valid.py", "natborder.py", "p_factor_all_fields.py",
    "p_factor_soil_groups.py", "row_grade.py",
)
REQUIRED = set(MASK_FILTERS) | {
    "job_wc.py", "wclib.py", "wc_strict.py", "job_usrows.py", "hist_smp.py",
    "agglib.py", "rusle.py", "fin_erosion.py", "p_factor_within_fields.py",
    "fin_roads.py", "road_geometry.py", "field_tables_blocks.py", "job_path.py", "job_path2.py",
}
JOB = '''"""Build strict WorldCover masks after completing all census chunks."""
import sys
from wc_strict import run

if __name__ == "__main__":
    if len(sys.argv) not in (2,3) or (len(sys.argv)==3 and sys.argv[2]!="--verify" and not sys.argv[2].isdigit()):
        raise SystemExit("Usage: python job_wc.py YEAR [--verify]")
    run(int(sys.argv[1]), verify="--verify" in sys.argv[2:])
'''

def rewrite(name,source):
    """Transform only recognized statements. Stop if a source file has drifted."""
    if name=="job_wc.py":
        return JOB
    if name=="wclib.py":
        return '"""Strict WorldCover query routines."""\nfrom wc_strict import wclass, WorldCoverFailure\n'
    changes=[]
    prefix=''
    if name in MASK_FILTERS:
        changes.append(("(W == 40) | (W == 0)","(W == 40)"))
    if name in ("fin_census.py","fin_mask.py","p_factor_all_fields.py","p_factor_soil_groups.py"):
        prefix="from wc_strict import read_mask\n"
        changes.append(("np.load(q) if q.exists() else np.zeros(len(E), 'u1')","read_mask(q, len(E))"))
    if name=="fin_country_se.py":
        prefix="from wc_strict import read_mask\n"
        changes.append(("np.load(CACHE / 'census2025_wc' / os.path.basename(p))",
                        "read_mask(CACHE / 'census2025_wc' / os.path.basename(p), len(E))"))
    if name=="fin_census.py":
        changes.append(("cr2 = crop | (s < 2)","cr2 = crop"))
    if name=="agglib.py":
        prefix="from wc_strict import read_mask\n"
        changes.extend([
            ("np.load(q) if wc and q.exists() else np.zeros(len(E),'u1')",
             "read_mask(q,len(E)) if wc else np.zeros(len(E),'u1')"),
            ("np.isin(W,wcmask)|(W==0) if wcmask","((W==40)&np.isin(W,wcmask)) if wcmask"),
            ("ok&=crop|(s<2)","ok&=crop")])
    if name=="rusle.py":
        prefix="from wc_strict import read_mask\n"
        changes.extend([
            ("if cf_.exists():","if not cf_.is_file(): raise FileNotFoundError(cf_)\n        if cf_.is_file():"),
            ("np.load(wf) if wf.exists() else np.zeros(len(E), 'u1')","read_mask(wf, len(E))")])
    if name in ("job_usrows.py","hist_smp.py"):
        changes.extend([
            ("from wclib import wclass","from wclib import wclass, WorldCoverFailure"),
            ("except Exception as e: err = repr(e)","except WorldCoverFailure: raise\n            except Exception as e: err = repr(e)")])
    if name in ("job_path.py","job_path2.py"):
        changes.append(("((f.wc == 40) | (f.wc == 0))","(f.wc == 40)"))
    if name in ("fin_erosion.py","p_factor_within_fields.py"):
        changes.append(("((f.wc == 40) | ((f.wc == 0) & (known < .95)))","(f.wc == 40)"))
    if name in ("field_tables_blocks.py","fin_roads.py","road_geometry.py"):
        changes.append(("E.wc.isin([0, 40])","E.wc.eq(40)"))
    if name=="fin_mask.py":
        source=source.replace("where alone land cover was looked up","with lower slopes left outside the screen")
    for old,new in changes:
        if source.count(old)!=1: raise ValueError(f"{name} differs from the reviewed source: {old}")
        source=source.replace(old,new)
    if name in REQUIRED and re.search(r"(?:W|f\.wc)\s*==\s*0|\.wc\.isin\(\[0,\s*40",source):
        raise ValueError(f"Unexpected legacy zero-class filter in {name}")
    return prefix+source

def prepare(src,dst,mode):
    if mode not in ("legacy","native40","overview40"): raise ValueError(mode)
    src=Path(src).resolve(); dst=Path(dst).resolve()
    if dst.exists(): raise FileExistsError(f"Choose a new directory: {dst}")
    if (src/"worldcover_mode.txt").exists(): raise RuntimeError("Start from the original code directory")
    files={p.name:p for p in src.iterdir() if p.is_file() and not p.is_symlink()
           and (p.suffix in ('.py','.md','.toml','.yaml','.yml') or p.name in (
               'requirements.txt','road_explore.txt','road_r4_explore.txt',
               'us_curve_sortings.csv','us_curve_eye.json'))}
    missing=REQUIRED-set(files)
    if missing: raise FileNotFoundError(str(sorted(missing)))
    output={}
    for name,f in files.items():
        if mode!="legacy" and name=="check_block.py":
            # This comparison expects the historical overview reader.
            continue
        data=f.read_bytes()
        if mode!="legacy" and name in REQUIRED:
            text=rewrite(name,data.decode("utf-8-sig").replace("\r\n","\n"))
            compile(text,name,'exec')
            data=text.encode('utf8')
        output[name]=data
    dst.mkdir(parents=True,exist_ok=False)
    for name,data in output.items(): (dst/name).write_bytes(data)
    (dst/"worldcover_mode.txt").write_text(mode+"\n",encoding="utf8")
    print(mode,"created",dst)
    if mode!="legacy":
        print("After the full census, run job_wc.py 2025, then job_wc.py 2025 --verify before analysis.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("legacy","overview40","native40"))
    p.add_argument("output",type=Path)
    args=p.parse_args()
    prepare(Path(__file__).resolve().parent,args.output,args.mode)

