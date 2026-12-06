"""Kilavuz sahneleri: parca parca, patlatilmis, dokulu goruntu; kismi katlama."""
import numpy as np, trimesh, pickle
from PIL import Image
from doku import Renkci, SAG, OL, MD
from cizim3b import kamera
from acinim import *
COK, hepsi, NS = pickle.load(open(SAG/'yerlesim.pkl', 'rb'))
RK = {k: Renkci(k, COK[k]) for k in COK}
PARCA = {(p['mod'], p['ad']): p for p in hepsi}
def eleman(mod, ad, kay=(0, 0, 0), vurgu=False, soluk=False):
    """model konumunda bir parca"""
    m = mod.rstrip('R'); C = COK[m]; p = PARCA[(mod, ad)]
    ti = np.where(np.isin(C.yuz2fac, list(p['yer'])))[0]
    V = C.P[C.F[ti]].copy(); sag = mod == 'hemR'
    if sag: V = V*[-1, 1, 1]; V = V[:, ::-1]
    return dict(V=V+np.array(kay, float), mod=m, ti=ti, sag=sag, kay=np.array(kay, float), vurgu=vurgu, soluk=soluk, R=None, ref=C.P[C.F[ti]])
def modul(mod, kay=(0, 0, 0), haric=(), **k):
    return [eleman(mod, p['ad'], kay, **k) for p in hepsi if p['mod'] == mod and p['ad'] not in haric]
def katla(mod, ad, oran):
    """parcayi oran (0 duz, 1 tam) kadar katla -> eleman listesi"""
    C = COK[mod]; p = PARCA[(mod, ad)]; f0 = max(p['yer'], key=lambda f: C.alan(f)); G = {f0: {k: np.r_[q, 0.] for k, q in p['yer'][f0].items()}}; yig = [f0]
    while yig:
        f = yig.pop(0); h = C.fac[f]; N = np.zeros(3)
        for q in range(len(h)): N += np.cross(G[f][h[q]]-G[f][h[0]], G[f][h[(q+1) % len(h)]]-G[f][h[0]])
        N /= np.linalg.norm(N)
        for a, b in zip(h, h[1:]+h[:1]):
            e = (min(a, b), max(a, b))
            if e not in p['kat']: continue
            o = [x for x in C.kenar[e] if x != f][0]
            if o in G: continue
            A0, B0 = p['yer'][f][a], G[f][a]; u2 = p['yer'][f][b]-A0; u2 = u2/np.linalg.norm(u2); u = G[f][b]-B0; u /= np.linalg.norm(u)
            w2 = np.array([-u2[1], u2[0]]); w = np.cross(N, u); ac = np.radians(C.dih(e))*oran
            w_ = -w*np.cos(ac)-N*np.sin(ac)      # komsu, kenarin obur yaninda
            G[o] = {k: B0+((q-A0)@u2)*u+((q-A0)@w2)*-w_ for k, q in p['yer'][o].items()}; yig.append(o)
    els = []
    for f in G:
        ti = np.where(C.yuz2fac == f)[0]
        els.append(dict(V=np.array([[G[f][k] for k in C.F[t]] for t in ti]), mod=mod, ti=ti, sag=False, kay=np.zeros(3), vurgu=False, soluk=False, ref=C.P[C.F[ti]]))
    return els
def goruntu(els, az, el, px=900, dosya=None, pay=1.05, arka=True, golge=True):
    V = np.vstack([e['V'].reshape(-1, 3) for e in els]); F = np.arange(len(V)).reshape(-1, 3)
    kim = np.concatenate([np.full(len(e['ti']), i) for i, e in enumerate(els)]); yer = np.concatenate([np.arange(len(e['ti'])) for e in els])
    m = trimesh.Trimesh(V, F, process=False)
    d, r, u = kamera(az, el); X = V@r; Y = V@u; cx, cy = (X.max()+X.min())/2, (Y.max()+Y.min())/2
    wx, wy = (X.max()-X.min())/2*pay, (Y.max()-Y.min())/2*pay; ss = 2; W = px*ss; H = int(px*wy/wx)*ss
    ol = wx*2/W
    gx = (np.arange(W)+.5)*ol-wx; gy = wy-(np.arange(H)+.5)*ol
    GX, GY = np.meshgrid(gx, gy); O = (cx+GX.ravel())[:, None]*r+(cy+GY.ravel())[:, None]*u+d*600
    ray = trimesh.ray.ray_pyembree.RayMeshIntersector(m)
    loc, ri, tri = ray.intersects_location(O, np.broadcast_to(-d, O.shape), multiple_hits=False)
    img = np.full((H*W, 3), 255.); fid = np.full(H*W, -1, int); col = np.zeros((len(loc), 3)); K = np.full(H*W, -1, int)
    N = m.face_normals[tri]; on = (N@d) > 0
    for i, e in enumerate(els):
        s = (kim[tri] == i)
        if not s.any(): continue
        k = yer[tri[s]]
        b = trimesh.triangles.points_to_barycentric(m.triangles[tri[s]], loc[s])
        ref = e['ref'][k]
        if e['sag']: ref = ref[:, ::-1]
        p3 = (ref*b[:, :, None]).sum(1)
        c = RK[e['mod']](p3, e['ti'][k]) if e.get('renk') is None else np.tile(np.array(e['renk'], float), (len(p3), 1))
        if e['soluk']: c = c*.35+235*.65
        c = np.where(on[s][:, None], c, np.array([246, 243, 236.]))
        col[s] = c
    L = d*.75+u*.55-r*.35; L /= np.linalg.norm(L); n2 = np.where(on[:, None], N, -N)
    sh = .62+.42*np.clip(n2@L, 0, 1); sh = np.where(on, sh, sh*.9)
    img[ri] = np.clip(col*sh[:, None], 0, 255); fid[ri] = tri; K[ri] = kim[tri]
    # kenarlar: facet sinirlari ince, parca sinirlari koyu
    facet = np.concatenate([(COK[e['mod']].yuz2fac[e['ti']] if e.get('renk') is None else e['fac'])+1000*i for i, e in enumerate(els)]); FI = np.where(fid >= 0, facet[np.maximum(fid, 0)], -1).reshape(H, W); KI = K.reshape(H, W)
    im = img.reshape(H, W, 3)
    def sinir(A):
        z = np.zeros(A.shape, bool); z[:, 1:] |= A[:, 1:] != A[:, :-1]; z[1:] |= A[1:] != A[:-1]; return z
    im[sinir(FI)] *= .72
    z = sinir(KI); z[:-1] |= z[1:]; z[:, :-1] |= z[:, 1:]; im[z] *= .35
    vur = [i for i, e in enumerate(els) if e['vurgu']]
    if vur:
        from scipy import ndimage as ndi
        M = np.isin(KI, vur); zz = ndi.binary_dilation(M, iterations=5) & ~M; im[zz] = (215, 30, 60)
    im = im.reshape(H//ss, ss, W//ss, ss, 3).mean((1, 3)).astype(np.uint8)
    if dosya: Image.fromarray(im).save(dosya)
    def iz(q):      # 3B -> (0..1, 0..1) goruntu konumu (sol-alt)
        return ((q@r-cx)+wx)/(2*wx), ((q@u-cy)+wy)/(2*wy)
    def gorunur(q, pay_=.8):
        q = np.atleast_2d(q); l, i, _ = ray.intersects_location(q+d*600, np.tile(-d, (len(q), 1)), multiple_hits=False)
        o = np.zeros(len(q), bool); o[i] = ((l-q[i])@d) < pay_; return o
    return im, iz, gorunur

def kaide():
    kose, prof, taban, tavan = pickle.load(open(SAG/'kaide.pkl', 'rb')); V = []; fac = []
    for i in range(len(prof)):
        h = np.minimum(np.array(prof[i])-.3, tavan); q = [kose[i]*(1-s)+kose[i+1]*s for s in np.linspace(0, 1, len(h))]
        for j in range(len(h)-1):
            a, b = np.r_[q[j], taban], np.r_[q[j+1], taban]; c, d = b+[0, 0, h[j+1]], a+[0, 0, h[j]]
            V += [[a, b, c], [a, c, d]]; fac += [i, i]
    V = np.array(V); return dict(V=V, mod=None, ti=np.arange(len(V)), sag=False, kay=np.zeros(3), vurgu=False, soluk=False, ref=V, renk=(214, 214, 210), fac=np.array(fac))
