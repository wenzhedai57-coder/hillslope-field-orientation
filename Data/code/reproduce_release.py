"""Run read-only checks on the complete release. No downloads or raw input caches needed."""
import argparse
from pathlib import Path
import sys,subprocess,shutil,os,tempfile
ROOT=Path(__file__).resolve().parents[1]
CODE=ROOT/'code'
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='New directory for verification files outside Data')
    args=p.parse_args()
    out=args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix="hillslope-"))
    if out.is_relative_to(ROOT):raise ValueError('Choose a destination outside Data')
    if args.out:out.mkdir(parents=True,exist_ok=False)
    print('Recalculation directory',out,flush=True)
    for sub in ['figure_data','sensitivity','worldcover','code']: (out/sub).mkdir()
    for f in (ROOT/'worldcover').glob('*_mask.csv.gz'):shutil.copyfile(f,out/'worldcover'/f.name)
    shutil.copyfile(ROOT/'worldcover/coordinate_checksums.csv',out/'worldcover/coordinate_checksums.csv')
    def run(name,*params):
        print('Running',name,flush=True)
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MPLBACKEND="Agg",MPLCONFIGDIR=str(out/'mpl'),PYTHONDONTWRITEBYTECODE="1")
        with (out/(name+'.log')).open('wb') as f:
            subprocess.run([sys.executable,'-X','utf8',name+'.py',*map(str,params)],cwd=CODE,env=env,check=True,stdout=f)
    run('verify_public_tables')
    run('link_photo_ratings','--search','--output',out/'code/us_curve_linkage.csv')
    run('table3_linkage','--out',out/'figure_data')
    run('figure7_check','--out',out/'sensitivity')
    run('figure7','--out',out/'plots')
    run('worldcover_summary','--out',out/'worldcover')
    import pandas as pd
    n=0
    for q in sorted(out.glob('*/*.csv')):
        if q.name=='coordinate_checksums.csv':continue
        v=ROOT/q.relative_to(out)
        a,b=pd.read_csv(v),pd.read_csv(q)
        pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,rtol=1e-6,atol=1e-8)
        n+=1
        print(q.name,len(a),'rows verified')
    if n<9:raise ValueError('Incomplete set of tables')
    print('Completed the offline checks on release tables. See verify_public_tables.log for main estimates.')
if __name__=='__main__':main()

