
import sys; sys.path.insert(0, '.'); from turnlib import *; import warnings, traceback, os, multiprocessing as mp; warnings.filterwarnings('ignore')
year = 2025; OUT = CACHE / 'turn2025'; os.makedirs(OUT, exist_ok=True)
def run(a):
    z, k, g = a; p = OUT / f'z{z:02d}_{k:04d}_{g}.npz'
    if p.exists(): return 0
    t = time.time()
    for a_ in range(3):
        try: r = turn_group(z, g, year); break
        except Exception: err = traceback.format_exc()[-300:]; time.sleep(2); r = 'ERR'
    if isinstance(r, str):
        open(CACHE / 'turn2025.log', 'a').write(f'ERR {z} {k} {g} {err}\n')
        raise RuntimeError(f'FTW direction job failed for zone {z} group {g}: {err}')
    n = 0 if r is None else len(r['lon'])
    if n: np.savez(p, **r)
    open(CACHE / 'turn2025.log', 'a').write(f'{z} {k} {g} {n} {time.time() - t:.0f}\n'); return n
if __name__ == '__main__':
    W = []; rng = np.random.default_rng(7)
    for z in sorted(IV[IV.year == year].zone.unique()):
        R, m, S = footer(int(z), year); c = np.column_stack([np.floor((S[:, 0] + S[:, 2]) / 2), np.floor((S[:, 1] + S[:, 3]) / 2)]); o = np.lexsort((c[:, 1], c[:, 0]))
        W += [(int(z), k, int(rng.choice(o[i:i + 24]))) for k, i in enumerate(range(0, len(o), 24))]      # one random row group from each of the 1,168 chunks
    rng.shuffle(W); W = [(int(a), int(b), int(c)) for a, b, c in W]; L = CACHE / 'turn2025.log'; done = {tuple(map(int, l.split()[:3])) for l in open(L) if l.split() and l.split()[0].isdigit()} if L.exists() else set(); W = [w for w in W if w not in done]; W = W[::-1] if len(sys.argv) > 2 else W; print(len(W), 'row groups left', flush=True)
    with mp.get_context('spawn').Pool(int(sys.argv[1]), maxtasksperchild=80) as p:
        n = 0
        for x in p.imap_unordered(run, W): n += x
    print('done', n, flush=True)
