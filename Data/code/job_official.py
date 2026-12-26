
import sys; sys.path.insert(0,'.'); from officiallib import *; import warnings, traceback; warnings.filterwarnings('ignore'); censusmax=3
import censuslib; censuslib.NMAX=4
for c in sys.argv[1].split(','):
    if (CACHE/f'official/{c}.parquet').exists(): continue
    t=time.time()
    try: print(c,collection(c,int(sys.argv[2])),round(time.time()-t),flush=True)
    except Exception as e: print(c,'ERR',traceback.format_exc()[-500:],flush=True); raise
