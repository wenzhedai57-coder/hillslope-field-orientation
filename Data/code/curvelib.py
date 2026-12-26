
# Local direction of rows against the local contour: finds rows that bend with the hill
import sys; sys.path.insert(0, '.'); import numpy as np, cv2, math; from censuslib import slopes
def tensor(v, g, m, s1=.35, s2=4., sw=3.):
    G = lambda a, s: cv2.GaussianBlur(a, (0, 0), s); v = v.astype('f4'); M = m.astype('f4'); f = v * M + v[m].mean() * (1 - M); hp = G(f, max(s1 / g, .6)) - G(f, s2 / g); hp = hp / (np.sqrt(G(hp * hp, 8 / g)) + .5); gx = cv2.Sobel(hp, cv2.CV_32F, 1, 0, ksize=3); gy = -cv2.Sobel(hp, cv2.CV_32F, 0, 1, ksize=3); A, B, D = G(gx * gx, sw / g), G(gy * gy, sw / g), G(gx * gy, sw / g); E = np.hypot(A - B, 2 * D); coh = E / (A + B + 1e-6); ph = .5 * np.arctan2(2 * D, A - B) + np.pi / 2; return (90 - np.degrees(ph)) % 180, coh
def local(r):
    im, v, g, m, conv, T, t, ring = r
    if m.sum() * g * g < 600: return None
    az, coh = tensor(v, g, m); w = np.where(m, coh ** 2, 0); s = max(4, int(round(8 / g))); H, W = v.shape[0] // s, v.shape[1] // s
    if H < 2 or W < 2: return None
    B = lambda a: a[:H * s, :W * s].reshape(H, s, W, s).sum((1, 3)); a2 = np.radians(2 * az); ww, cc, ss, nn = B(w), B(w * np.cos(a2)), B(w * np.sin(a2)), B(m.astype('f4')); k = nn > .5 * s * s
    if k.sum() < 6: return None
    i, j = np.nonzero(k); x, y = T.c + (j + .5) * s * g, T.f - (i + .5) * s * g; lo, la = t.transform(x, y, direction='INVERSE'); S = slopes(np.asarray(lo), np.asarray(la)); con = (S[:, 1] + 90) % 180; Z = (cc[k] + 1j * ss[k]) * np.exp(-2j * np.radians(conv)); wk = ww[k]; ok = np.isfinite(con); Z, wk, con = Z[ok], wk[ok], con[ok]; zc = np.exp(2j * np.radians(con)); q = Z * np.conj(zc); cell = np.abs(Z) / np.maximum(wk, 1e-9); d = np.degrees(np.angle(q)) / 2
    R1, R2 = np.abs(Z.sum()) / wk.sum(), np.abs(q.sum()) / wk.sum(); nz = np.abs(Z).sum() / wk.sum(); return dict(R1=float(R1), R2=float(R2), phi0=float(np.degrees(np.angle(q.sum())) / 2), az1=float(np.degrees(np.angle(Z.sum())) / 2 % 180), Aloc=float(q.real.sum() / np.abs(Z).sum()), s15=float(np.abs(Z)[np.abs(d) < 15].sum() / np.abs(Z).sum()), nz=float(nz), coh=float(coh[m].mean()), nc=int(ok.sum()), turn=float(1 - np.abs(zc.sum()) / len(zc)), slope=float(np.nanmedian(S[:, 0]))), (i, j, s, con, conv, S)
