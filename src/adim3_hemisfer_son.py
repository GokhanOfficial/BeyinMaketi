"""Duzlestirme, sulkus olugu, hacim duzeltme -> hem_son.pkl"""
from geometri import *
m, b, s = pickle.load(open(SAG/'kabuk.pkl', 'rb'))
pm, lob, *_ = pial()
F, P, R, zin, deg, ozel = pickle.load(open(SAG/'hem_low0.pkl', 'rb'))
P = P.copy(); n = len(P)
# elle temizlik: temas yuzeyi (beyin sapi yuvasi) dort koseli, simetrik olacak sekilde
F, R = daralt(F, R, 2, 1); F, R = daralt(F, R, 5, 0)
SABIT = {0: (0, -38, ZSEAT), 1: (-13.5, -36, ZSEAT), 3: (-15.5, -20, ZSEAT), 4: (0, -15.5, ZSEAT), 23: (0, -5, -14)}
ky = [set() for _ in range(n)]
for f, r in zip(F, R):
    for x in f: ky[x].add(r)
onM = np.array([4 in k for k in ky]); onS = np.array([5 in k for k in ky])
tri = [(0, 1), (0, 2), (1, 2)]
hull_t = cKDTree(m.vertices)
def kisit(P):
    P[onM, 0] = 0
    P[onS, 2] = ZSEAT
    P[:, 0] = np.minimum(P[:, 0], 0)
    for k, q in SABIT.items(): P[k] = q
    return P
P = kisit(P)
# hacim duzeltme: yuzlerin icbukey/disbukey ortalama sapmasini koselere dagit
W = np.array([[.34, .33, .33], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6], [.45, .45, .1], [.45, .1, .45], [.1, .45, .45]])
P0 = P.copy()
for it in range(6):
    t = trimesh.Trimesh(P, F, process=False)
    disp = np.zeros((n, 3)); w = np.zeros(n)
    for k, f in enumerate(F):
        if R[k] >= 4: continue
        q = W@P[f]; d, i = hull_t.query(q)
        sd = ((m.vertices[i]-q)*t.face_normals[k]).sum(1).mean()
        disp[f] += sd*t.face_normals[k]*t.area_faces[k]; w[f] += t.area_faces[k]
    P = kisit(P+.35*disp/np.maximum(w, 1e-9)[:, None])
    print('ort sapma', np.abs(disp).sum()/w.sum())
print('kose kaymasi max', np.linalg.norm(P-P0, axis=1).max())
# sulkus olugu: F/P, F/T, P/T ve O sinir koseleri, pial derinligine gore
t = trimesh.Trimesh(P, F, process=False); N = t.vertex_normals
inter = trimesh.ray.ray_pyembree.RayMeshIntersector(pm)
ol = np.zeros(n)
for k in range(n):
    l = {x for x in ky[k]} & {0, 1, 2, 3}
    if len(l) < 2 or onM[k] or onS[k]: continue
    q = m.vertices[hull_t.query(P[k])[1]]
    yak = hull_t.query_ball_point(q, 5.)
    o_ = m.vertices[yak]+m.vertex_normals[yak]*3
    loc, ri, _ = inter.intersects_location(o_, -m.vertex_normals[yak], multiple_hits=False)
    dep = np.linalg.norm(loc-o_[ri], axis=1)-3
    der = np.percentile(dep, 80)
    tab_ = {frozenset((0, 2)): 5.5, frozenset((1, 2)): 4.5, frozenset((0, 1)): 4.0}
    mx = max([v for kk, v in tab_.items() if kk <= l], default=1.5)
    ol[k] = np.clip(der, 1.0, mx)
P = P-ol[:, None]*N
P = kisit(P)
t = trimesh.Trimesh(P, F, process=False)
print('olukli kose', (ol > 0).sum(), ol[ol > 0].round(1))
F, R = duzlem_ucgenle(F, P, R, 4, (1, 2, 1))     # normali +x : (y,z) saat yonu tersi
F, R = duzlem_ucgenle(F, P, R, 5, (0, 1, -1))    # normali -z
kul = np.unique(F); yeni = -np.ones(n, int); yeni[kul] = np.arange(len(kul))
F = yeni[F]; P = P[kul]; ky = [ky[k] for k in kul]
t = trimesh.Trimesh(P, F, process=False)
ozel = {e for e, ts in kenar_yuz(F).items() if R[ts[0]] != R[ts[1]]}
print('kesisme', kesis(P, F), 'kose', len(P), 'yuz', len(F), np.bincount(R))
for (a_, b_), ts in kenar_yuz(F).items():
    l = np.linalg.norm(P[a_]-P[b_])
    if l < 11: print('  kisa', a_, b_, round(l, 1), R[ts])
kk = sorted((round(float(kalite(P, f)), 2), tuple(int(x) for x in f)) for f, r in zip(F, R) if r < 4)[:6]; print('kalite', kk)
print('su gecirmez', t.is_watertight, 'hacim cm3', t.volume/1000, 'kabuk', m.volume/1000)
pickle.dump((F, P, R, ozel, ky), open(SAG/'hem_son.pkl', 'wb'))
from cizim3b import render; from PIL import Image
C = np.array([[240, 150, 140], [250, 215, 120], [150, 205, 140], [140, 180, 235], [225, 215, 205], [160, 160, 160.]])
vw = [(180, 0), (200, 25), (0, 0), (150, 10), (180, -89.9)]
Image.fromarray(np.hstack([render(t, C[R], a, e, 480) for a, e in vw[:3]]+[render(t, C[R], 0, -35, 480), render(t, C[R], 180, -89.9, 480, merkez=np.array([-20,-25,-9.]), yari=32)])).save(sys.argv[1])
