from geometri import *
m, b, s = pickle.load(open(SAG/'kabuk.pkl', 'rb'))
pm, lob, *_ = pial()
L = float(sys.argv[2]) if len(sys.argv) > 2 else 22.
def hazirla():
    ok = np.where(lob < 4)[0]
    lab = lob[ok[cKDTree(pm.vertices[ok]).query(m.vertices)[1]]].copy()
    x, y, z = m.vertices.T; N = m.vertex_normals
    lab = yumusat_etiket(m, lab, 4, 60)
    tab = (np.abs(z-ZSEAT) < 1.0) & (N[:, 2] < -.35) & (x > -18) & (y > -40) & (y < -12)
    med = (x > -7.5)
    # medyal: ustte/arkada normali yana bakanlar
    med &= (N[:, 0] > -.1) | (x > -3)
    lab[med] = 4
    sm = yumusat_etiket(m, np.where(lab == 4, 1, 0), 2, 40)
    base = np.where(sm == 1, 4, np.where(lab == 4, -1, lab))
    if (base < 0).any():
        i = base < 0; base[i] = base[~i][cKDTree(m.vertices[~i]).query(m.vertices[i])[1]]
    tab = yumusat_etiket(m, np.where(tab, 1, 0), 2, 8) == 1
    base[tab] = 5
    base = yumusat_etiket(m, base, 6, 10)
    return base
lab = hazirla()
for c in range(6): print(c, (lab == c).sum())
# yogunluk: temporal uc ve alt kisimda biraz daha sik
x, y, z = m.vertices.T
yog = np.full(len(x), 1.0)
yog[lab == 4] = 1.6
yog[lab == 5] = .8
A = komsu(m); A.data[:] = 1; dg = np.asarray(A.sum(1)).ravel()
for _ in range(80): yog = .5*yog+.5*(A@yog)/dg
pickle.dump((lab, yog), open(SAG/'hem_lab.pkl', 'wb'))
best = None
for toh in range(6):
    sites, F, zin, nb = dusuk(m, lab, L, yog, tohum=toh, atla=(4, 5), it=40, ince=5, ince_k=.5)
    P = m.vertices[sites].copy()
    t = trimesh.Trimesh(P, F, process=False)
    print(toh, 'kose', len(P), 'yuz', len(F), 'su gecirmez', t.is_watertight, 'euler', t.euler_number, 'sinir', nb, 'zincir', [len(q) for q in zin])
    if t.is_watertight and t.euler_number == 2: best = (sites, F, zin, nb); break
sites, F, zin, nb = best
F = ozellik_zorla(F, zin)
ozel = {tuple(sorted(e)) for c in zin for e in zip(c[:-1], c[1:])}
F = iyilestir(F, P, m, ozel)
# hangi kose hangi bolgelere degiyor (zincir komsulugundan)
deg = [set() for _ in P]
nb_h = [[] for _ in m.vertices]
for i, j in m.edges_unique: nb_h[i].append(j); nb_h[j].append(i)
for k, sk in enumerate(sites):
    deg[k] = {lab[sk]} | {lab[q] for q in nb_h[sk]}
    if k < nb:
        for q in nb_h[sk]: deg[k] |= {lab[r] for r in nb_h[q]}
pickle.dump((sites, F, zin, nb, P, deg), open(SAG/'hem_ham.pkl', 'wb'))
# yuz bolgesi
def bolge(F, P):
    tr = cKDTree(m.vertices); R = []
    for f in F:
        W = np.array([[.34, .33, .33], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6]])
        l = lab[tr.query(W@P[f])[1]]; R.append(np.bincount(l, minlength=6).argmax())
    return np.array(R)
# seviye: sinir zincirleri boyunca tasan (flood) kumeler
E = kenar_yuz(F); adj = [[] for _ in F]
for e, ts in E.items():
    if e not in ozel and len(ts) == 2: adj[ts[0]].append(ts[1]); adj[ts[1]].append(ts[0])
kume = -np.ones(len(F), int); c = 0
for i in range(len(F)):
    if kume[i] >= 0: continue
    st = [i]; kume[i] = c
    while st:
        q = st.pop()
        for r in adj[q]:
            if kume[r] < 0: kume[r] = c; st.append(r)
    c += 1
R = bolge(F, P); R2 = np.array([np.bincount(R[kume == kume[i]], minlength=6).argmax() for i in range(len(F))])
print('kume', c, [(k, (kume == k).sum(), np.bincount(R[kume == k], minlength=6)) for k in range(c)])
print('yuz sayilari', np.bincount(R2, minlength=6))
pickle.dump((F, P, R2, zin, deg, ozel), open(SAG/'hem_low0.pkl', 'wb'))
from cizim3b import render; from PIL import Image
C = np.array([[240, 150, 140], [250, 215, 120], [150, 205, 140], [140, 180, 235], [225, 215, 205], [160, 160, 160.]])
t = trimesh.Trimesh(P, F, process=False)
vw = [(180, 0), (0, 0), (90, 0), (180, 89.9), (180, -89.9)]
Image.fromarray(np.vstack([np.hstack([render(m, C[lab], a, e, 480, duz=False) for a, e in vw]), np.hstack([render(t, C[R2], a, e, 480) for a, e in vw])])).save(sys.argv[1])
