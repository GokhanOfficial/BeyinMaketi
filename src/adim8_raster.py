"""Her sayfanin dokusu (400 dpi, seffaf) -> veri/sayfa_N.png ; sag hemisfer = sol sayfanin aynasi"""
import pickle, sys
from doku import *
from acinim import *
from PIL import Image
DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 400
COK, hepsi, NS = pickle.load(open(SAG/'yerlesim.pkl', 'rb'))
W, H_ = int(round(210/25.4*DPI)), int(round(297/25.4*DPI)); mm = 25.4/DPI
nhem = max(p['sayfa'] for p in hepsi if p['mod'] == 'hem')+1
Rk = {k: Renkci(k, COK[k]) for k in COK}
import matplotlib.path as mp
def yap(s):
    img = np.zeros((H_, W, 3), np.float32); alan = np.zeros((H_, W), np.uint8)
    for p in [q for q in hepsi if q['sayfa'] == s and q['mod'] != 'kaide']:
        C = COK[p['mod']]; R = Rk[p['mod']]
        for f, y in p['yer'].items():
            for ti in np.where(C.yuz2fac == f)[0]:
                T = C.F[ti]; q = np.array([y[k] for k in T]); P3 = C.P[T]
                x0, y0 = np.floor((q.min(0)-.2)/mm).astype(int); x1, y1 = np.ceil((q.max(0)+.2)/mm).astype(int)
                X, Y = np.meshgrid(np.arange(x0, x1), np.arange(y0, y1)); pt = np.stack([(X+.5)*mm, (Y+.5)*mm], -1).reshape(-1, 2)
                A = np.column_stack([q[1]-q[0], q[2]-q[0]]); uv = np.linalg.solve(A, (pt-q[0]).T).T
                ic = (uv[:, 0] >= -2e-3) & (uv[:, 1] >= -2e-3) & (uv.sum(1) <= 1+2e-3)
                if not ic.any(): continue
                b = np.clip(np.column_stack([1-uv[ic].sum(1), uv[ic]]), 0, 1); b /= b.sum(1)[:, None]
                c = R(b@P3, np.full(ic.sum(), ti))
                r = H_-1-Y.ravel()[ic]; cc = X.ravel()[ic]
                img[r, cc] = c; alan[r, cc] = 1
    # tasma payi 0.8 mm
    d, idx = ndi.distance_transform_edt(alan == 0, return_indices=True)
    tas = (d > 0) & (d <= .8/mm)
    img[tas] = img[idx[0][tas], idx[1][tas]]
    a = np.where((alan > 0) | tas, 255, 0).astype(np.uint8)
    return np.dstack([img.clip(0, 255).astype(np.uint8), a])
for s in range(NS):
    mods = {p['mod'] for p in hepsi if p['sayfa'] == s}
    if mods <= {'kaide'}: continue
    if 'hemR' in mods: im = np.array(Image.open(SAG/f'sayfa_{s-nhem}.png'))[:, ::-1]
    else: im = yap(s)
    Image.fromarray(im).save(SAG/f'sayfa_{s}.png'); print(s, im.shape, mods, flush=True)
