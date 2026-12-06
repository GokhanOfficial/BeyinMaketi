from geometri import *
beyF, sapF, o = pickle.load(open(SAG/'sap_bey.pkl', 'rb'))
_, _, sh = pickle.load(open(SAG/'kabuk.pkl', 'rb'))
# ---------------- beyin sapi: yatay 8-gen halkalar
def yp(z): return PY+PK*(z-PZ)
aci = np.radians([-62, -18, 22, 55])      # sag yari: -90 = on (ventral, +y) ... asagida y ters
def kesit(z, yc):
    """z duzleminde kabuk kesiti, merkezden isinlarla sag yari 3 nokta"""
    sec = sh.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
    q = np.vstack([e for e in sec.discrete]); return q[:, :2]
for z in (-10, -14, -20, -26, -32, -38, -44, -50, -56, -62, -67):
    q = kesit(z, 0); print('kesit', z, 'x+-', round(q[:, 0].max(), 1), 'y', q[:, 1].min().round(1), q[:, 1].max().round(1), 'duzlem', round(yp(z), 1),
        'on genislik', q[q[:, 1] > q[:, 1].max()-3][:, 0].max().round(1))
# [z, on_y, on_x, yan_y, yan_x, arka_yan(y,x)]   (kesitlerden okunup simetriklestirildi)
halkalar = [
 # z      on               yan              arka
 (ZSEAT, (6.5, -18.6), (13.5, -27.0), (8.0, yp(ZSEAT))),
 (-18.5, (7.5, -19.0), (14.0, -29.0), (9.5, yp(-18.5))),
 (-26.0, (10.5, -13.0), (18.0, -27.5), (10.5, yp(-26))),
 (-37.0, (9.5, -16.5), (17.0, -31.5), (10.5, yp(-37))),
 (-45.5, (6.5, -27.5), (12.0, -36.5), (9.5, yp(-45.5))),
 (-58.0, (5.0, -36.0), (9.5, -43.5), (5.5, -51.0)),
 (-76.0, (3.8, -44.5), (7.0, -49.0), (3.8, -53.5)),
]
P = []; F = []; R = []
for z, *pts in halkalar:
    for x, y in pts: P.append((x, y, z))
    for x, y in pts[::-1]: P.append((-x, y, z))
P = np.array(P, float); nh = len(halkalar)
def ekle(a, b, c, d, r):      # dortgen a-b (ust halka) c-d (alt): disbukey kosegen sec
    n = np.cross(P[b]-P[a], P[c]-P[a])
    if abs(n@(P[d]-P[a])) < 1e-6*np.linalg.norm(n): pass
    v1 = [(a, b, c), (b, d, c)]; v2 = [(a, b, d), (a, d, c)]
    def ic(v):                # sirt mi vadi mi
        f, g = v; nn = np.cross(P[f[1]]-P[f[0]], P[f[2]]-P[f[0]]); k = [x for x in g if x not in f][0]
        return nn@(P[k]-P[f[0]])
    v = v1 if ic(v1) <= ic(v2) else v2
    for t in v: F.append(t); R.append(r)
# simetrik kosegen icin sag yariyi kur, sola yansit
def ayna(i): return (i//6)*6+5-i % 6
for h in range(nh-1):
    r = 10 if h == 0 else (11 if h < 4 else 12)
    for k in range(2):
        n0 = len(F); ekle(h*6+k, h*6+k+1, (h+1)*6+k, (h+1)*6+k+1, r)
        for t in F[n0:]: F.append(tuple(ayna(x) for x in t)[::-1]); R.append(r)
    ekle(h*6+2, h*6+3, (h+1)*6+2, (h+1)*6+3, r); ekle(h*6+5, h*6+0, (h+1)*6+5, (h+1)*6+0, r)
F = np.array(F); R = np.array(R)
for hh, r in ((0, 13), (nh-1, 14)):
    h = list(range(hh*6, hh*6+6)); T = kulak(h if hh == 0 else h, {x: (P[x][0]*-1, P[x][1]) for x in h}) if hh == 0 else kulak(h[::-1], {x: (P[x][0], P[x][1]) for x in h})
    T = [tuple(t) for t in T]
    F = np.vstack([F, T]); R = np.r_[R, np.full(len(T), r)]
t = trimesh.Trimesh(P, F, process=False); t.fix_normals(); F = np.array(t.faces); P = np.array(t.vertices)
print('SAP', t.is_watertight, t.volume/1000, len(F), kesis(P, F))
sap = (F, P, R)
# ---------------- beyincik (sol yari -> ayna)
I, J, K = np.meshgrid(*[np.arange(256)+o[i] for i in range(3)], indexing='ij', sparse=True)
v = beyF & (arka(J, K) < 7)
r_ = 7; v = ndi.binary_fill_holes(v)
er = ndi.distance_transform_edt(v) > r_; v = (ndi.distance_transform_edt(~er) <= r_) | (v & (np.abs(I) <= 14)) & (arka(J, K) < 0)
v = kapa(v, 4) & ((arka(J, K) < 0) | (np.abs(I) > 15))
hm = yuzey(v & (I <= 0), o, 1.0)
x, y, z = hm.vertices.T; N = hm.vertex_normals
a = arka(y, z)
lab = np.where(z > -30-.12*(y+60), 0, 1)                 # ust / alt (yatay fissur)
C = (np.abs(a) < 1.2) & (N[:, 1] > .7) & (x > -10.5) & (z < -18) & (z > -44.5)
C = yumusat_etiket(hm, C.astype(int), 2, 8) == 1
lab[C] = 2
lab[(x > -.6)] = 3
lab = yumusat_etiket(hm, lab, 4, 12)
L = float(sys.argv[2])
yog = np.full(len(x), 1.0)
for toh in range(20):
    sites, F, zin, nb = dusuk(hm, lab, L, yog, tohum=toh, atla=(2, 3), it=40, ince=2, ince_k=.8)
    P = hm.vertices[sites].copy(); t = trimesh.Trimesh(P, F, process=False)
    if t.is_watertight and t.euler_number == 2: break
print('beyincik yari', toh, len(P), len(F), t.is_watertight)
F = ozellik_zorla(F, zin); ozel = {tuple(sorted(e)) for c in zin for e in zip(c[:-1], c[1:])}
F = iyilestir(F, P, hm, ozel)
E = kenar_yuz(F); adj = [[] for _ in F]
for e, ts in E.items():
    if e not in ozel: adj[ts[0]].append(ts[1]); adj[ts[1]].append(ts[0])
kume = -np.ones(len(F), int); c = 0
for i in range(len(F)):
    if kume[i] >= 0: continue
    st = [i]; kume[i] = c
    while st:
        for r in adj[st.pop()]:
            if kume[r] < 0: kume[r] = c; st.append(r)
    c += 1
tr = cKDTree(hm.vertices); W = np.array([[.34, .33, .33], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6]])
R0 = np.array([np.bincount(lab[tr.query(W@P[f])[1]], minlength=4).argmax() for f in F])
R = np.array([np.bincount(R0[kume == kume[i]], minlength=4).argmax() for i in range(len(F))])
print('kume', [(k, np.bincount(R0[kume == k], minlength=4)) for k in range(c)], np.bincount(R, minlength=4))
for r in (2, 3):
    for k in sorted({int(q) for f in F[R == r] for q in f}): print(r, k, P[k].round(1), sorted({int(R[i]) for i in range(len(F)) if k in F[i]}))
pickle.dump((F, P, R, hm, lab, sap), open(SAG/'bey_ham.pkl', 'wb'))
from cizim3b import render; from PIL import Image
CC = np.array([[235, 170, 200], [205, 130, 175], [160, 160, 160], [220, 220, 220.]])
t = trimesh.Trimesh(P, F, process=False); ts = trimesh.Trimesh(sap[1], sap[0], process=False)
vw = [(180, 0), (270, 10), (90, 0), (270, 60), (180, -80)]
Image.fromarray(np.vstack([np.hstack([render(hm, CC[lab], a, e, 400, duz=False) for a, e in vw]), np.hstack([render(t, CC[R], a, e, 400) for a, e in vw]),
   np.hstack([render(ts, np.tile([230, 190, 120.], (len(ts.faces), 1)), a, e, 400) for a, e in vw])])).save(sys.argv[1])
