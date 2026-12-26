# Rows of hillslope fields before satellite steering (1990s to 2004) and in 2019 or later, from the open photograph services of four American states; pixels of 1 m, same detector as in the main test
import sys, os; sys.path.insert(0, '.'); from rowlib import *; from curvelib import local; import pandas as pd, urllib.parse, types, warnings; warnings.filterwarnings('ignore'); C = '.'; UA_ = {'User-Agent': 'research (field direction study)'}
KS, KY, PA = 'https://services.kansasgis.org/arcgis7/rest/services/IMAGERY_STATEWIDE/', 'https://kyraster.ky.gov/arcgis/rest/services/ImageServices/', 'https://imagery.pasda.psu.edu/arcgis/rest/services/pasda/'; MN = 'https://imageserver.gisdata.mn.gov/cgi-bin/wms'
LAY = {'KS': dict(early=['Kansas_DOQQ_2002', 'Kansas_DOQQ_1991'], late=['FSA_NAIP_2023_Color', 'FSA_NAIP_2021_Color', 'FSA_NAIP_2019_Color'], mid=['FSA_NAIP_2008_Color', 'FSA_NAIP_2010_Color']), 'MN': dict(early=['fsa', 'doq'], late=['fsa2023', 'fsa2021', 'fsa2019'], mid=['fsa2008', 'fsa2009']), 'KY': dict(early=['Ky_DOQ_BW_PHASE1_1M', 'Ky_DOQ_BW_PHASE2_1M'], late=['Ky_NAIP_2024_2FT', 'Ky_NAIP_2022_2FT', 'Ky_NAIP_2020_2FT'], mid=['Ky_NAIP_2010_1M', 'Ky_NAIP_2012_1M']), 'PA': dict(early=['NAIP2004_WEB', 'DOQ99'], late=['NAIP2022WEB', 'NAIP2019WEB', 'NAIP2017WEB'], mid=['NAIP2010WEB', 'NAIP2008_WEB'])}
def grab(st, lay, box, w, h):
    b = ','.join(f'{v:.2f}' for v in box)
    if st == 'MN': u = MN + '?' + urllib.parse.urlencode(dict(SERVICE='WMS', VERSION='1.3.0', REQUEST='GetMap', LAYERS=lay, STYLES='', CRS='EPSG:3857', BBOX=b, WIDTH=w, HEIGHT=h, FORMAT='image/jpeg'))
    elif st == 'PA': u = PA + lay + '/MapServer/export?' + urllib.parse.urlencode(dict(bbox=b, bboxSR=3857, imageSR=3857, size=f'{w},{h}', format='jpg', dpi=96, transparent='false', f='image'))
    else: u = (KS if st == 'KS' else KY) + lay + '/ImageServer/exportImage?' + urllib.parse.urlencode(dict(bbox=b, bboxSR=3857, imageSR=3857, size=f'{w},{h}', format='jpg', compressionQuality=90, interpolation='RSP_BilinearInterpolation', f='image'))
    for a in range(3):
        try:
            r = urllib.request.urlopen(urllib.request.Request(u, headers=UA_), timeout=60); d = r.read(); im = cv2.imdecode(np.frombuffer(d, 'u1'), cv2.IMREAD_COLOR)
            if im is None: return None, d[:80]
            return im, ''
        except Exception as e: err = repr(e)[:80]; time.sleep(2 * (a + 1))
    return None, err
def get1(st, lay, ll, fine, maxm=420.):
    """image of 1 m ground pixels around a field, eroded mask, and what curvelib.local needs"""
    c = shapely.get_coordinates(shapely.get_exterior_ring(ll)); lat = c[:, 1].mean(); k = math.cos(math.radians(lat)); X = np.radians(c[:, 0]) * R0; Y = R0 * np.log(np.tan(np.pi / 4 + np.radians(c[:, 1]) / 2)); p = shapely.centroid(shapely.polygons(np.column_stack([X, Y]))); cx, cy = shapely.get_x(p), shapely.get_y(p); x0, x1 = max(X.min() - 4 / k, cx - maxm / 2 / k), min(X.max() + 4 / k, cx + maxm / 2 / k); y0, y1 = max(Y.min() - 4 / k, cy - maxm / 2 / k), min(Y.max() + 4 / k, cy + maxm / 2 / k); W, H = max(int(round((x1 - x0) * k)), 20), max(int(round((y1 - y0) * k)), 20); x1, y0 = x0 + W / k, y1 - H / k; f = 2 if fine else 1; im, err = grab(st, lay, (x0, y0, x1, y1), W * f, H * f)
    if im is None: return None, str(err)
    if im.shape[0] != H * f or im.shape[1] != W * f: return None, 'size'
    if fine: im = cv2.resize(im, (W, H), interpolation=cv2.INTER_AREA)
    v = im.astype('f4').mean(2); m = np.zeros((H, W), 'u1'); cv2.fillPoly(m, [np.round(np.column_stack([(X - x0) * k, (y1 - Y) * k])).astype('i4')], 1); dt = cv2.distanceTransform(m, cv2.DIST_L2, 5); er = min(8., .22 * 2 * float(dt.max())); m = dt > er
    if m.sum() == 0 or v[m].std() < 1 or ((v[m] < 2) | (v[m] > 253)).mean() > .5: return None, 'blank'
    T = types.SimpleNamespace(c=0., f=0.); tf = lambda x, y, direction=None: (np.degrees((x0 + np.asarray(x) / k) / R0), np.degrees(2 * np.arctan(np.exp((y1 + np.asarray(y) / k) / R0)) - np.pi / 2)); return (im, v.astype('u1'), 1., m, 0., T, types.SimpleNamespace(transform=tf), None), ''
def one(a):
    n, st, ll = a; O = []
    for per in PERS:
        keep, best = [], 0.
        for lay in LAY[st][per]:
            r, err = get1(st, lay, ll, per == 'late')
            if r is None: O.append(dict(n=n, per=per, lay=lay, err=err)); continue
            q = rows(np.repeat(r[1][..., None], 3, 2), r[2], r[3]); d = dict(n=n, per=per, lay=lay, r=q[0] % 180, peak=q[1], second=q[2], coh=q[3]); O.append(d); keep.append((r, d)); best = max(best, q[1] if np.isfinite(q[0]) else 0.)
            if best > .6: break
        if best <= .5:
            for r, d in keep:
                try:
                    q = local(r)
                    if q is not None: d.update({k: q[0][k] for k in ('R1', 'R2', 'phi0', 'az1', 'Aloc', 's15', 'nz', 'nc', 'turn')})
                except Exception as ex: d['err2'] = repr(ex)[:80]
    return O
if __name__ == '__main__':
    st = sys.argv[1]; lim = int(sys.argv[2]); nt = int(sys.argv[3]); PERS = tuple(sys.argv[4].split(',')) if len(sys.argv) > 4 else ('early', 'late'); H = pd.read_pickle(f'{C}/hist_smp.pkl'); H['i'] = np.arange(len(H)); H = H[H.st == st]; H['t'] = np.floor(H.lat).astype(int) * 1000 + np.floor(H.lon).astype(int); H = H.sort_values(['t', 'i'])
    if lim: H = H.iloc[:: max(1, len(H) // lim)][:lim]
    R = []; t0 = time.time(); out = f'{C}/hist_{st}{"_test" if lim else ""}{"_mid" if PERS == ("mid",) else ""}.pkl'
    if not lim and os.path.exists(out + '.part'): P = pd.read_pickle(out + '.part'); R = P.to_dict('records'); H = H[~H.i.isin(P.n)]; print(st, 'already read', P.n.nunique(), 'left', len(H), flush=True)
    with cf.ThreadPoolExecutor(nt) as ex:
        for k, o in enumerate(ex.map(one, [(int(i), st, ll) for i, ll in zip(H.i, H.ll)])):
            R += o
            if k % 50 == 49: print(st, k + 1, len(H), 'photographs', len(R), round(time.time() - t0), flush=True); pd.DataFrame(R).to_pickle(out + '.part')
    Q = pd.DataFrame(R); Q.to_pickle(out); e = Q.get('err', pd.Series(index=Q.index, dtype=object)); ok = Q[e.isna()]; print(st, 'done', len(Q), 'errors', Q[e.notna()].groupby(['lay', 'err']).size().sort_values(ascending=False).head(6).to_dict(), 'photographs', ok.groupby('lay').size().to_dict(), 'share read, one photograph', ok.assign(k=ok.peak > .5).groupby('lay').k.mean().round(2).to_dict(), round(time.time() - t0), flush=True)
