# Hillslope cropland by World Reference Base soil group and country
import sys; sys.path.insert(0, '.'); from agglib import *; import p_factor_all_fields as cp, pickle
part, npart = int(sys.argv[1]), int(sys.argv[2]); F = sorted(glob.glob(str(CACHE / 'census2025/*.npy')))[part::npart]; NC = cp.NC; X = np.zeros((31, NC, 3))
for p in F:
    E = np.load(p); q = CACHE / 'census2025_wc' / os.path.basename(p); W = np.load(q) if q.exists() else np.zeros(len(E), 'u1')
    if len(E) == 0: continue
    ok = (E['s45'] >= 300) & (E['s45'] < 4000) & ((W == 40) | (W == 0)); E = E[ok]
    if len(E) == 0: continue
    s, th, A, el, ar = cols(E); m = el >= 1.5; c = country(E['lon'], E['lat']).astype('i8'); c = np.where(c < NC, c, 0); g = cp.wrb(E['lon'].astype('f8'), E['lat'].astype('f8')).astype('i8'); ix = g * NC + c
    for j, v in enumerate((ar, ar * m, ar * m * A)): X[..., j] += np.bincount(ix, v, minlength=31 * NC).reshape(31, NC)
np.save(CACHE / f'p_factor_soil_groups_{part}.npy', X); print('done')
