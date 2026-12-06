"""Adim 1: gercek MR yuzeyinden dusuk cokgenli, duz yuzlu kapali kabuklar."""
import numpy as np, trimesh, sys, pickle
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
from veri_yukle import *

ZSEAT = -9.0           # beyin sapi ust yuzeyi (temas duzlemi)
# beyincik-sap temas duzlemi: y = PY + PK*(z-PZ)
PY, PZ, PK = -38.5, -15.0, 0.30
def arka(y, z): return y-(PY+PK*(z-PZ))          # <0 : duzlemin arkasi (beyincik tarafi)

# ---------------------------------------------------------------- yardimci
def cekirdek(mesh, lo, hi):
    ax = [np.arange(lo[i], hi[i]+1) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3).astype(float)
    ic = np.zeros(len(G), bool)
    adet = 400000
    for s in range(0, len(G), adet): ic[s:s+adet] = mesh.contains(G[s:s+adet])
    return ic.reshape([len(a) for a in ax])

def kapa(v, r):
    v = np.pad(v, int(r)+3)
    d = ndi.distance_transform_edt(~v) <= r
    e = ndi.distance_transform_edt(d) > r
    p = int(r)+3
    return (e | v)[p:-p, p:-p, p:-p]

def buyut(v, r): return ndi.distance_transform_edt(~v) <= r

def yuzey(v, o, sig=1.0, taubin=10):
    lab, n = ndi.label(v)
    v = lab == np.argmax(np.bincount(lab.ravel())[1:])+1
    v = ndi.binary_fill_holes(v)
    f = ndi.gaussian_filter(np.pad(v, 4).astype(float), sig)
    V, F, _, _ = marching_cubes(f, .5)
    m = trimesh.Trimesh(V+np.array(o)-4, F[:, ::-1], process=True)
    ps = m.split(only_watertight=False)
    m = max(ps, key=lambda p: len(p.faces))
    if m.volume < 0: m.invert()
    trimesh.smoothing.filter_taubin(m, iterations=taubin)
    return m

def komsu(m):
    E = m.edges_unique; n = len(m.vertices)
    w = np.linalg.norm(m.vertices[E[:, 0]]-m.vertices[E[:, 1]], axis=1)
    return coo_matrix((np.r_[w, w], (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(n, n)).tocsr()

def yumusat_etiket(m, lab, k, it=40, sabit=None):
    A = komsu(m); A.data[:] = 1
    d = np.asarray(A.sum(1)).ravel()
    H = np.eye(k)[lab]
    H0 = H.copy()
    for _ in range(it):
        H = .5*H+.5*(A@H)/d[:, None]
        if sabit is not None: H[sabit] = H0[sabit]
    lab = H.argmax(1)
    # kucuk adalari komsuya kat
    for _ in range(3):
        for c in range(k):
            idx = np.where(lab == c)[0]
            if len(idx) == 0: continue
            n, cc = connected_components(A[idx][:, idx])
            if n > 1:
                big = np.argmax(np.bincount(cc))
                bad = idx[cc != big]
                H[bad, c] = -1; lab[bad] = H[bad].argmax(1)
    return lab

# ---------------------------------------------------------------- sinir egrileri
def egriler(m, lab, bilgi=False):
    V, F = m.vertices, m.faces
    kn = {}; P = []; adj = {}
    def node(key, p):
        if key not in kn: kn[key] = len(P); P.append(p); adj[kn[key]] = []
        return kn[key]
    kav = set()
    L = lab[F]
    for t in np.where((L[:, 0] != L[:, 1]) | (L[:, 1] != L[:, 2]))[0]:
        f = F[t]; ids = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            if lab[f[a]] != lab[f[b]]:
                i, j = sorted((f[a], f[b])); ids.append(node((i, j), (V[i]+V[j])/2))
        if len(ids) == 2: x, y = ids; adj[x].append(y); adj[y].append(x)
        else:
            c = node(('t', t), V[f].mean(0)); kav.add(c)
            for x in ids: adj[x].append(c); adj[c].append(x)
    P = np.array(P); zinc = []; gor = set()
    tr = cKDTree(V)
    def cift(c):
        q = tr.query(c[len(c)//2], k=12)[1]; return set(lab[q].tolist())
    def yuru(s, n):
        yol = [s, n]; gor.add((s, n)); gor.add((n, s))
        while yol[-1] not in kav:
            nx = [q for q in adj[yol[-1]] if q != yol[-2]]
            if not nx or (yol[-1], nx[0]) in gor: break
            gor.add((yol[-1], nx[0])); gor.add((nx[0], yol[-1])); yol.append(nx[0])
        return yol
    for s in kav:
        for n in adj[s]:
            if (s, n) not in gor: zinc.append(P[yuru(s, n)])
    for s in adj:
        for n in adj[s]:
            if (s, n) not in gor: zinc.append(P[yuru(s, n)])
    return [(c, cift(c)) for c in zinc] if bilgi else zinc

def ornekle(c, L):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]
    kapali = np.linalg.norm(c[0]-c[-1]) < 1e-6
    n = max(3 if kapali else 1, int(round(d[-1]/L)))
    t = np.linspace(0, d[-1], n+1)
    return np.stack([np.interp(t, d, c[:, i]) for i in range(3)], 1)

# ---------------------------------------------------------------- jeodezik Voronoi -> dusuk cokgen
def dusuk(m, lab, L, yog=None, it=30, tohum=0, atla=(), ince=None, ince_k=.5):
    """lab: bolge etiketi; sinirlar ozellik cizgisi olur. atla: ic nokta konmayacak bolgeler."""
    rng = np.random.RandomState(tohum)
    A = komsu(m); V = m.vertices
    if yog is not None:     # yerel aralik katsayisi
        E = A.tocoo(); A = coo_matrix((E.data/((yog[E.row]+yog[E.col])/2), (E.row, E.col)), shape=A.shape).tocsr()
    tree = cKDTree(V); sab = []; zincirler = []
    for c, ikili in sorted(egriler(m, lab, True), key=lambda q: -(ince in q[1])):
        k_ = ince_k if ince in ikili else 1.
        q = tree.query(ornekle(c, L*k_))[1]; z = []
        for x in q:
            if sab:
                d = np.linalg.norm(V[sab]-V[x], axis=1); k = d.argmin()
                if d[k] < L*.32*k_: x = sab[k]
            if x not in sab: sab.append(x)
            if not z or z[-1] != x: z.append(x)
        zincirler.append(z)
    sites = list(sab)
    gecer = ~np.isin(lab, atla)
    while True:
        d = dijkstra(A, indices=sites, min_only=True)
        d[~gecer] = 0
        k = d.argmax()
        if d[k] < L*.82: break
        sites.append(k)
    nb = len(sab); sites = np.array(sites)
    for _ in range(it):
        d, p, src = dijkstra(A, indices=sites, min_only=True, return_predecessors=True)
        for k in range(nb, len(sites)):
            idx = np.where(src == sites[k])[0]
            c = V[idx].mean(0); sites[k] = idx[((V[idx]-c)**2).sum(1).argmin()]
    d, p, src = dijkstra(A, indices=sites, min_only=True, return_predecessors=True)
    pos = {s: i for i, s in enumerate(sites)}
    sl = np.array([pos[s] for s in src])
    T = sl[m.faces]
    T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])]
    zincirler = [[pos[x] for x in z] for z in zincirler]
    return sites, T, zincirler, nb

def kenar_yuz(F):
    E = {}
    for t, f in enumerate(F):
        for a, b in ((0, 1), (1, 2), (2, 0)): E.setdefault(tuple(sorted((int(f[a]), int(f[b])))), []).append(t)
    return E

def cevir(F, e, E):
    """e kenarini cevir; yeni F doner ya da None"""
    if len(E[e]) != 2: return None
    t1, t2 = E[e]; a, b = e
    c = [x for x in F[t1] if x not in e][0]; d = [x for x in F[t2] if x not in e][0]
    if c == d or tuple(sorted((c, d))) in E: return None
    f = list(F[t1]); i = f.index(a)
    G = F.copy()
    if f[(i+1) % 3] == b: G[t1] = [c, a, d]; G[t2] = [d, b, c]   # t1 = a,b,c
    else: G[t1] = [a, c, d]; G[t2] = [b, d, c]
    return G

def ozellik_zorla(F, zincirler):
    for z in zincirler:
        for a, b in zip(z[:-1], z[1:]):
            if a == b: continue
            e = tuple(sorted((a, b)))
            for _ in range(4):
                E = kenar_yuz(F)
                if e in E: break
                # a ve b'yi ayiran kenari bul
                adaylar = [k for k, ts in E.items() if len(ts) == 2 and
                           {[x for x in F[ts[0]] if x not in k][0], [x for x in F[ts[1]] if x not in k][0]} == {a, b}]
                if not adaylar: print('   ozellik kenari yok', a, b); break
                G = cevir(F, adaylar[0], E)
                if G is None: break
                F = G
    return F

def kalite(P, f):
    a, b, c = P[f]; l = np.linalg.norm([b-a, c-b, a-c], axis=1)
    return 4*np.sqrt(3)*.5*np.linalg.norm(np.cross(b-a, c-a))/(l**2).sum()

def iyilestir(F, P, hull, ozel, tur=4, kmin=.45):
    """hull'a yaklasimi iyilestiren kenar cevirmeleri"""
    tree = cKDTree(hull.vertices)
    for _ in range(tur):
        n = 0
        for e in list(kenar_yuz(F)):
            E = kenar_yuz(F)
            if e not in E or e in ozel: continue
            G = cevir(F, e, E)
            if G is None: continue
            t1, t2 = E[e]
            c, d = [x for x in F[t1] if x not in e][0], [x for x in F[t2] if x not in e][0]
            q0 = min(kalite(P, F[t]) for t in (t1, t2)); q1 = min(kalite(P, G[t]) for t in (t1, t2))
            d0 = tree.query([P[e[0]]*(1-s)+P[e[1]]*s for s in (.3, .5, .7)])[0].max()
            d1 = tree.query([P[c]*(1-s)+P[d]*s for s in (.3, .5, .7)])[0].max()
            n0 = np.cross(P[G[t1]][1]-P[G[t1]][0], P[G[t1]][2]-P[G[t1]][0]); n1 = np.cross(P[G[t2]][1]-P[G[t2]][0], P[G[t2]][2]-P[G[t2]][0])
            if n0@n1 < 0: continue
            if (q1 >= kmin and d1 < d0-.5) or (q0 < kmin and q1 > q0*1.15 and d1 < d0+2): F = G; n += 1
        if n == 0: break
    return F

# ---------------------------------------------------------------- temizlik
def halka(F):
    """yuz kumesinin sinir halkasi (yonlu)"""
    yon = {(int(f[i]), int(f[(i+1) % 3])) for f in F for i in range(3)}
    nxt = {a: b for a, b in yon if (b, a) not in yon}
    s = next(iter(nxt)); h = [s]
    while nxt[h[-1]] != s:
        h.append(nxt[h[-1]])
        assert len(h) <= len(nxt)
    assert len(h) == len(nxt), 'birden cok halka'
    return h

def kulak(h, Q):
    """basit cokgeni ucgenle (Q: 2B, saat yonu tersi)"""
    h = list(h); T = []
    def alan(a, b, c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    while len(h) > 3:
        ad = []
        for i in range(len(h)):
            a, b, c = h[i-1], h[i], h[(i+1) % len(h)]
            A = alan(Q[a], Q[b], Q[c])
            if A <= 1e-9: continue
            if any(alan(Q[a], Q[b], Q[p]) >= 0 and alan(Q[b], Q[c], Q[p]) >= 0 and alan(Q[c], Q[a], Q[p]) >= 0 for p in h if p not in (a, b, c)): continue
            l = [np.linalg.norm(np.subtract(Q[x], Q[y])) for x, y in ((a, b), (b, c), (c, a))]
            ad.append((A/sum(q*q for q in l), i, (a, b, c)))
        assert ad, 'ucgenlenemedi'
        _, i, t = max(ad); T.append(t); h.pop(i)
    T.append(tuple(h)); return T

def daralt(F, R, a, b):
    """a -> b"""
    F = F.copy(); F[F == a] = b
    ok = (F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 2] != F[:, 0])
    return F[ok], R[ok]

def duzlem_ucgenle(F, P, R, r, eks):
    """r bolgesini halkasindan yeniden ucgenle. eks: (u,v) eksen indeksleri + isaret"""
    h = halka(F[R == r])
    Q = {x: (eks[2]*P[x][eks[0]], P[x][eks[1]]) for x in h}
    T = kulak(h, Q)
    F = np.vstack([F[R != r], np.array(T)]); R = np.r_[R[R != r], np.full(len(T), r)]
    return F, R

def kesis(P, F, P2=None, F2=None):
    """kenar-ucgen kesismeleri (ortak koseli ciftler haric)"""
    ayni = P2 is None
    if ayni: P2, F2 = P, F
    bad = []
    v0 = P2[F2[:, 0]]; e1 = P2[F2[:, 1]]-v0; e2 = P2[F2[:, 2]]-v0
    for a, b in kenar_yuz(F):
        o_ = P[a]; dd = P[b]-P[a]
        h = np.cross(dd, e2); det = (e1*h).sum(1)
        with np.errstate(all='ignore'):
            s_ = o_-v0; u = (s_*h).sum(1)/det; q = np.cross(s_, e1); v = (q@dd)/det; tt = (e2*q).sum(1)/det
            hit = (np.abs(det) > 1e-9) & (u >= 0) & (v >= 0) & (u+v <= 1) & (tt >= 0) & (tt <= 1)
        for k in np.where(hit)[0]:
            if ayni and (a in F2[k] or b in F2[k]): continue
            bad.append((a, b, int(k)))
    return bad
