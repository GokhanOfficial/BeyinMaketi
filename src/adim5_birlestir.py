"""beyincigi aynala, tum parcalari olcekle, carpisma denetimi -> model.pkl"""
from geometri import *
F, P, R, hm, lab, sap = pickle.load(open(SAG/'bey_ham.pkl', 'rb'))
P = P.copy()
ky = [set(R[(F == k).any(1)].tolist()) for k in range(len(P))]
ust = [k for k in range(len(P)) if 2 in ky[k]]
def ydz(z): return PY+PK*(z-PZ)
orta = [k for k in ust if 3 in ky[k]]; yan = [k for k in ust if 3 not in ky[k]]
orta.sort(key=lambda k: -P[k][2]); yan.sort(key=lambda k: -P[k][2])
print('temas kose', orta, yan)
for k, z in zip(yan, np.linspace(-20, -43, len(yan))): P[k] = (-11.5, ydz(z), z)
zt = np.linspace(-18.6, -45, len(orta))
for k, z in zip(orta, zt): P[k] = (0, ydz(z), z)
onM = np.array([3 in k for k in ky]); P[onM, 0] = 0
# hacim duzeltme
tr = cKDTree(hm.vertices); W = np.array([[.34, .33, .33], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6], [.45, .45, .1], [.45, .1, .45], [.1, .45, .45]])
sab = np.array([2 in k for k in ky])
for it in range(6):
    t = trimesh.Trimesh(P, F, process=False); disp = np.zeros_like(P); w = np.zeros(len(P))
    for k, f in enumerate(F):
        if R[k] >= 2: continue
        q = W@P[f]; d, i = tr.query(q); sd = ((hm.vertices[i]-q)*t.face_normals[k]).sum(1).mean()
        disp[f] += sd*t.face_normals[k]*t.area_faces[k]; w[f] += t.area_faces[k]
    Q = P+.35*disp/np.maximum(w, 1e-9)[:, None]; Q[sab] = P[sab]; P = Q; P[onM, 0] = 0
def kis(P):
    ust_ = np.maximum(0, (np.abs(P[:, 0])-22)*.35); lim = ydz(P[:, 2])-.6+ust_
    P[:, 1] = np.where(sab, P[:, 1], np.minimum(P[:, 1], lim)); return P
P = kis(P)
# aynala
F = F[R != 3]; R = R[R != 3]
n = len(P); harita = np.arange(n); yeni = []
for k in range(n):
    if not onM[k]: harita[k] = n+len(yeni); yeni.append(P[k]*[-1, 1, 1])
P = np.vstack([P, yeni]); F = np.vstack([F, harita[F][:, ::-1]]); R = np.r_[R, R]
# temas cokgenini yeniden ucgenle (normali +y tarafi): (x,z) icin isaret
h = halka(F[R == 2]); Q = {x: (-P[x][0], P[x][2]) for x in h}
F = np.vstack([F[R != 2], kulak(h, Q)]); R = np.r_[R[R != 2], np.full(len(h)-2, 2)]
kul = np.unique(F); yn = -np.ones(len(P), int); yn[kul] = np.arange(len(kul)); F = yn[F]; P = P[kul]
t = trimesh.Trimesh(P, F, process=False)
print('BEYINCIK', t.is_watertight, t.volume/1000, 'yuz', len(F), np.bincount(R), 'kesis', kesis(P, F))
for (a_, b_), ts in kenar_yuz(F).items():
    l = np.linalg.norm(P[a_]-P[b_])
    if l < 10: print('  kisa', a_, b_, round(l, 1), P[a_].round(1), P[b_].round(1))
print(' kalite', sorted((round(float(kalite(P, f)), 2), int(r)) for f, r in zip(F, R))[:8])
hF, hP, hR, _, _ = pickle.load(open(SAG/'hem_son.pkl', 'rb'))
sF, sP, sR = sap
hPr = hP*[-1, 1, 1]; hFr = hF[:, ::-1]
# ------------ carpisma giderme: beyincik/sap <-> hemisfer
def ihlal(A, FA, B, FB): return kesis(A, FA, B, FB)+[(c, a, b) for a, b, c in kesis(B, FB, A, FA)]
HK = np.array([not ({4, 5} & set(hR[(hF == k).any(1)].tolist())) for k in range(len(hP))])
bosluk = 1.2
tb = trimesh.Trimesh(P, F, process=False)
for it in range(40):
    th = trimesh.Trimesh(hP, hF, process=False)
    # beyincik yuzey orneklerinin hemisfer icinde kalma derinligi
    def ornekle_(t, n=6000):
        a, b = trimesh.sample.sample_surface(t, n, seed=1); return a, b
    qs, fs = ornekle_(tb); s1 = trimesh.proximity.signed_distance(th, qs)      # + icerde
    qh, fh = ornekle_(th, 9000); s2 = trimesh.proximity.signed_distance(tb, qh)
    k1 = s1 > -bosluk; k2 = s2 > -bosluk
    if it % 5 == 0: print(it, 'derinlik', s1.max().round(2), s2.max().round(2), k1.sum(), k2.sum())
    if not k1.any() and not k2.any(): break
    dP = np.zeros_like(P); wP = np.zeros(len(P)); dH = np.zeros_like(hP); wH = np.zeros(len(hP))
    def isle(tm, q, f, s, d, w, yon):
        b = trimesh.triangles.points_to_barycentric(tm.triangles[f], q)
        for c in range(3):
            np.add.at(d, tm.faces[f][:, c], (b[:, c]*(s+bosluk))[:, None]*yon); np.add.at(w, tm.faces[f][:, c], b[:, c])
    if k1.any():
        cp, _, tid = trimesh.proximity.closest_point(th, qs[k1])
        isle(tb, qs[k1], fs[k1], s1[k1], dP, wP, th.face_normals[tid])
        isle(th, cp, tid, s1[k1], dH, wH, -th.face_normals[tid])
    if k2.any():
        cp, _, tid = trimesh.proximity.closest_point(tb, qh[k2])
        isle(th, qh[k2], fh[k2], s2[k2], dH, wH, tb.face_normals[tid])
        isle(tb, cp, tid, s2[k2], dP, wP, -tb.face_normals[tid])
    mP = np.array([2 not in set(R[(F == k).any(1)].tolist()) for k in range(len(P))])
    P = P+np.where((mP & (wP > 0))[:, None], .5*dP/np.maximum(wP, 1e-9)[:, None], 0)
    hP = hP+np.where((HK & (wH > 0))[:, None], .5*dH/np.maximum(wH, 1e-9)[:, None], 0)
    # simetri koru
    tr_ = cKDTree(P*[-1, 1, 1]); ay = tr_.query(P)[1]; P = (P+P[ay]*[-1, 1, 1])/2
    tb = trimesh.Trimesh(P, F, process=False)
print('hem-beyincik kesisme', ihlal(P, F, hP, hF))
print('hem-sap', ihlal(sP-[0, 0, .05], sF, hP, hF))
print('beyincik-sap', ihlal(P-[0, .05, 0], F, sP, sF))
print('oz kesisme', kesis(hP, hF), kesis(P, F), kesis(sP, sF))
th = trimesh.Trimesh(hP, hF, process=False); ts = trimesh.Trimesh(sP, sF, process=False); tb = trimesh.Trimesh(P, F, process=False)
OL = 165/(hP[:, 1].max()-hP[:, 1].min()); print('olcek', OL)
model = dict(olcek=OL, hem=(hF, hP*OL, hR), bey=(F, P*OL, R), sap=(sF, sP*OL, sR))
pickle.dump(model, open(SAG/'model.pkl', 'wb'))
tum = np.vstack([hP, hPr, P, sP])*OL; print('model boyutu mm', np.ptp(tum, axis=0).round(1), 'alan cm2', [round(x.area*OL**2/100) for x in (th, tb, ts)])
from cizim3b import render; from PIL import Image
CC = np.array([[240, 150, 140], [250, 215, 120], [150, 205, 140], [140, 180, 235], [225, 215, 205], [160, 160, 160.], [235, 170, 200], [205, 130, 175], [120, 120, 120], [0, 0, 0], [230, 190, 120], [215, 165, 90], [200, 140, 70], [120]*3, [120]*3])
X = trimesh.Trimesh(np.vstack([hP, hPr, P, sP]), np.vstack([hF, hFr+len(hP), F+2*len(hP), sF+2*len(hP)+len(P)]), process=False)
c = np.vstack([CC[hR], CC[hR], CC[R+6], CC[sR]])
vw = [(180, 0), (215, 20), (270, 0), (90, 0), (180, -89.9)]
hal = trimesh.Trimesh(np.vstack([hP, P, sP]), np.vstack([hF, F+len(hP), sF+len(hP)+len(P)]), process=False); ch = np.vstack([CC[hR], CC[R+6], CC[sR]])
Image.fromarray(np.vstack([np.hstack([render(X, c, a, e, 520) for a, e in vw]), np.hstack([render(hal, ch, a, e, 520) for a, e in [(0, 0), (0, -30), (330, 0), (90, 0), (40, -20)]])])).save(sys.argv[1])
