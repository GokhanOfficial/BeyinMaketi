"""Ham hacimler -> yuksek cozunurluklu kabuk yuzeyleri (sol hemisfer, beyincik, beyin sapi)"""
from geometri import *
pm, lob, *_ = pial()
d, o = aseg()
def simet(v):   # x -> -x ortalama (x=0 duzlemi etrafinda), yumusatilmis
    X = np.arange(v.shape[0])+o[0]
    ters = v[::-1]                    # indeks i -> x=o+255-i ; -x = -(o+i)
    kay = int((-(o[0]))-(o[0]+v.shape[0]-1))
    ters = np.roll(ters, kay, 0)
    return ndi.gaussian_filter(v.astype(float), 1.2)+ndi.gaussian_filter(ters.astype(float), 1.2) > 1.0
bey = simet(np.isin(d, [7, 8, 46, 47]))
sap = simet(np.isin(d, [16])); dv = np.isin(d, [15]); dien = np.isin(d, [28, 60, 14, 10, 49, 16])
I, J, K = np.meshgrid(*[np.arange(256)+o[i] for i in range(3)], indexing='ij', sparse=True)
bey = kapa(bey, 3)
dolgu = kapa(bey | sap | simet(dv), 4)
ar = arka(J, K)
sap &= True
beyF = (bey | (dolgu & (np.abs(I) <= 13) & (K < -12) & (K > -48))) & ((ar < 0) | (np.abs(I) > 13)) & ~(buyut(sap, 2.0) & (ar > 0))
sapF = (sap | (dolgu & (np.abs(I) <= 13) & (K < -12) & (K > -48) & ~bey)) & (ar >= 0) & (K <= ZSEAT)
pickle.dump((beyF, sapF, o), open(SAG/'sap_bey.pkl', 'wb'))
# sol hemisfer
lo = np.array([-80, -116, -60]); hi = np.array([10, 80, 90])
ic = cekirdek(pm, lo, hi)
sl = tuple(slice(lo[i]-o[i], hi[i]-o[i]+1) for i in range(3))
X = np.arange(lo[0], hi[0]+1)[:, None, None]; Z = np.arange(lo[2], hi[2]+1)[None, None]
h = kapa(ic, 7)
# orta hat: diensefalonu doldur, x<=0'da kes
h |= kapa((dien | np.isin(d, [251, 252, 253, 254, 255]))[sl] & (Z > ZSEAT), 5) & (X <= 0)
h = kapa(h, 4)
sapg = buyut(sap, 3.0)[sl]
h &= ~(sapg & (Z <= ZSEAT))
h &= ~buyut(beyF[sl], 2.0)
h &= X <= 0
m = yuzey(h, lo, 1.2); print('hemisfer', len(m.vertices), m.is_watertight, m.bounds)
b = yuzey(beyF, o, 1.0); print('beyincik', len(b.vertices), b.is_watertight, b.bounds)
s = yuzey(sapF, o, .8); print('sap', len(s.vertices), s.is_watertight, s.bounds)
pickle.dump((m, b, s), open(SAG/'kabuk.pkl', 'wb'))
from cizim3b import render; from PIL import Image
g = np.array([200, 190, 190.])
rows = []
for q in (m, b, s):
    c = np.tile(g, (len(q.faces), 1))
    rows.append(np.hstack([render(q, c, a, e, 450, duz=False) for a, e in [(180, 0), (0, 0), (90, 0), (270, 0), (270, -89.9)]]))
Image.fromarray(np.vstack(rows)).save(sys.argv[1])
