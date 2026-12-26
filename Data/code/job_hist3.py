# Rows measured cell by cell against the local contour also in photographs in which one direction was read, so that both periods are treated alike
import sys; sys.path.insert(0, '.'); import job_hist as J; from job_hist import *
KEY = ('R1', 'R2', 'phi0', 'az1', 'Aloc', 's15', 'nz', 'nc', 'turn')
def one3(a):
    n, st, ll, per, lay = a; r, err = get1(st, lay, ll, per == 'late')
    if r is None: return dict(n=n, per=per, lay=lay, err=err)
    try: q = local(r)
    except Exception as ex: return dict(n=n, per=per, lay=lay, err=repr(ex)[:80])
    return dict(n=n, per=per, lay=lay, **({k: q[0][k] for k in KEY} if q is not None else dict(err='small')))
if __name__ == '__main__':
    st, nt = sys.argv[1], int(sys.argv[2]); H = pd.read_pickle(f'{C}/hist_smp.pkl'); H['i'] = np.arange(len(H)); H = H[H.st == st].set_index('i'); Q = pd.read_pickle(f'{C}/hist_{st}.pkl'); Q = Q[Q.r.notna()].copy(); Q['key'] = np.maximum(Q.R1, Q.R2) * Q.nz
    b = Q.sort_values('peak').groupby(['n', 'per']).tail(1).set_index(['n', 'per']); rd = b.peak > .5; kl = Q[Q.key.notna()].groupby(['n', 'per']).key.max(); ok = lambda n, p: bool(rd.get((n, p), False)) or kl.get((n, p), 0) > .4
    T = [(int(n), st, H.ll[n], p, b.lay[(n, p)]) for n in H.index for p in ('early', 'late') if ok(n, 'early') and ok(n, 'late') and rd.get((n, p), False)]; T.sort(key=lambda t: (int(np.floor(H.lat[t[0]])) * 1000 + int(np.floor(H.lon[t[0]])), t[0])); R = []; out = f'{C}/hist3_{st}.pkl'; t0 = time.time()
    if os.path.exists(out + '.part'): P = pd.read_pickle(out + '.part'); R = P.to_dict('records'); s = set(zip(P.n, P.per)); T = [t for t in T if (t[0], t[3]) not in s]
    print(st, 'photographs to measure', len(T), flush=True)
    with cf.ThreadPoolExecutor(nt) as ex:
        for k, o in enumerate(ex.map(one3, T)):
            R.append(o)
            if k % 50 == 49: print(st, k + 1, len(T), round(time.time() - t0), flush=True); pd.DataFrame(R).to_pickle(out + '.part')
    Q = pd.DataFrame(R); Q.to_pickle(out); e = Q.get('err', pd.Series(index=Q.index, dtype=object)); print(st, 'done', len(Q), 'errors', Q[e.notna()].groupby(['lay', 'err']).size().head(6).to_dict(), round(time.time() - t0), flush=True)
