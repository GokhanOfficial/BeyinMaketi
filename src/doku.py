"""Anatomik doku: model yuzeyindeki 3B nokta -> renk (gercek pial yuzeye isin izleme)."""
import numpy as np, trimesh, pickle
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from veri_yukle import *
MD = pickle.load(open(SAG/'model.pkl', 'rb')); OL = MD['olcek']
RENK = {0: (238, 138, 128), 1: (250, 206, 98), 2: (134, 196, 128), 3: (118, 168, 228)}   # F P T O
BEY_UST, BEY_ALT, VERMIS = (214, 160, 214), (186, 128, 196), (232, 190, 226)
SAPR = {10: (244, 196, 140), 11: (232, 164, 96), 12: (208, 140, 82)}
TEMAS = (205, 205, 205)
_pm, _lob, _dk, _adlar, _sulc, _curv = pial()
_hull = pickle.load(open(SAG/'kabuk.pkl', 'rb'))[0]
_ray = trimesh.ray.ray_pyembree.RayMeshIntersector(_pm)
_rayh = trimesh.ray.ray_pyembree.RayMeshIntersector(_hull)
_VN = _pm.vertex_normals
_vf = np.zeros(len(_pm.vertices), int); _vf[_pm.faces[:, 0]] = np.arange(len(_pm.faces)); _vf[_pm.faces[:, 1]] = np.arange(len(_pm.faces)); _vf[_pm.faces[:, 2]] = np.arange(len(_pm.faces))
def _duz(x, n):
    from geometri import komsu
    A = komsu(_pm); A.data[:] = 1; d = np.asarray(A.sum(1)).ravel()
    for _ in range(n): x = .5*x+.5*(A@x)/d
    return x
_curvs = _duz(np.clip(_curv, -.6, .6).astype(float), 6)
# aseg orta hat haritasi
_d, _o = aseg()
def _orta():
    K = {'cc': [251, 252, 253, 254, 255], 'vent': [4, 5, 43, 44, 31, 63], 'tal': [10, 49], 'v3': [14], 'dien': [28, 60], 'sap': [16], 'fx': [2, 41, 77, 85, 26, 58, 11, 50]}
    xs = [128-i for i in range(0)]
    ix = lambda x: int(x-_o[0])
    H = []
    for k, xx in (('cc', (-3, 4)), ('vent', (-7, -2)), ('tal', (-7, -2)), ('v3', (-2, 2)), ('dien', (-7, -1)), ('sap', (-4, 1)), ('fx', (-7, -4))):
        H.append(ndi.gaussian_filter(np.isin(_d[ix(xx[0]):ix(xx[1])], K[k]).mean(0), 1.1))
    return np.array(H)
_H = _orta()
_ORENK = np.array([(248, 240, 222), (120, 140, 165), (226, 170, 150), (95, 115, 145), (214, 150, 130), (244, 196, 140), (238, 224, 206), (228, 205, 188)], float)
_W = np.array([1.6, .9, 1.1, .35, .9, .6, .35])
def orta_renk(y, z):
    q = np.array([y-_o[1], z-_o[2]])
    v = np.array([ndi.map_coordinates(h, q, order=1) for h in _H])*_W[:, None]
    v = np.vstack([v, np.full(v.shape[1], .16)])
    k = v.argmax(0); s = np.sort(v, 0); kenar = np.clip((s[-1]-s[-2])/.10, 0, 1)
    return _ORENK[k]*(.78+.22*kenar)[:, None]
_TON = {}
for _i, _a in enumerate(_adlar): _TON[_i] = [1.0, .955, 1.04, .98, 1.02][(_i*7) % 5]
_TONA = np.array([_TON[i] for i in range(len(_adlar))]+[1.])
def hemisfer(p, d, lob_zorla=None, med=False):
    """p: (n,3) ham mm (sol hemisfer), d: disa yon (n,3). lob_zorla: facet lobu ya da None"""
    off = 9.0 if med else 14.0
    O = p+d*off
    loc, ri, tri = _ray.intersects_location(O, -d, multiple_hits=True)
    t = ((O[ri]-loc)*d[ri]).sum(1)
    on = (_pm.face_normals[tri]*d[ri]).sum(1) > 0
    son = np.full(len(p), np.inf); hit = np.full(len(p), -1)
    lt = _lob[_pm.faces[tri, 0]]
    maskeler = [on & (t < 45)] if lob_zorla is None else [on & (t < 45), on & (t > off-8) & (t < 45), on & (lt == lob_zorla[ri]) & (t < off+16), ]
    for maske in maskeler:                # sonrakiler oncekileri ezer (oncelik: kendi lobu)
        i, tt, f = ri[maske], t[maske], tri[maske]
        s = np.argsort(tt)[::-1]
        son[i[s]] = tt[s]; hit[i[s]] = f[s]
    bos = np.where(hit < 0)[0]
    if len(bos):
        if med: kv = np.where(_lob < 4)[0]; q = p[bos]
        else: kv = np.where(_lob < 5)[0]; q = p[bos]
        nv = kv[cKDTree(_pm.vertices[kv]).query(q)[1]]
        hit[bos] = _vf[nv]; son[bos] = ((O[bos]-_pm.vertices[nv])*d[bos]).sum(1)
    col = np.tile(np.array([200, 190, 180.]), (len(p), 1)); lobh = np.full(len(p), 5); dkh = np.full(len(p), -1)
    ok = hit >= 0
    P = O[ok]-d[ok]*son[ok][:, None]; f = hit[ok]; yed = np.zeros(len(p), bool); yed[bos] = True; yed = yed[ok]
    b = trimesh.triangles.points_to_barycentric(_pm.triangles[f], P)
    vi = _pm.faces[f]; en = vi[np.arange(len(f)), b.argmax(1)]
    N = (_VN[vi]*b[:, :, None]).sum(1); N /= np.linalg.norm(N, axis=1)[:, None]
    cs = np.clip((N*d[ok]).sum(1), 0, 1); cs = np.where(yed, np.maximum(cs, .8), cs)
    b = np.clip(b, 0, 1); b /= b.sum(1)[:, None]
    lz, ly = [], []
    # kabuk derinligi
    lh, rh, th = _rayh.intersects_location(O[ok], -d[ok], multiple_hits=False)
    dep = np.zeros(len(f)); dep[rh] = np.linalg.norm(P[rh]-lh, axis=1); dep[yed] = 1.5
    cv = (_curvs[vi]*b).sum(1)
    lob = _lob[en]; dk = _dk[en]
    lobh[ok] = lob; dkh[ok] = dk
    L = lob.copy()
    if lob_zorla is not None: L = np.where(lob_zorla[ok] >= 0, lob_zorla[ok], L)
    insu = (lob == 4) & (lob_zorla[ok] >= 0 if lob_zorla is not None else True)
    base = np.array([RENK.get(k, (200, 190, 180)) for k in range(6)], float)[L]
    ton = _TONA[dk]; ton = np.where(L == lob, ton, 1.0)
    g = (.50+.50*cs**.8)*np.exp(-np.clip(dep-1.5, 0, 30)/13.)*np.clip(1-.55*np.clip(cv, -.25, .5), .72, 1.14)
    g = np.clip(1.06*g, .46, 1.12)
    cc = base*(ton*g)[:, None]
    # koyu golgede hafif mor/kahve ton
    k = np.clip((.78-g)/.5, 0, 1)[:, None]; cc = cc*(1-.25*k)+np.array([70, 40, 50.])*.25*k
    if med:
        mw = (lob == 5)
        pm_ = p[ok]
        if mw.any():
            cc[mw] = orta_renk(pm_[mw][:, 1], pm_[mw][:, 2])
    col[ok] = cc
    if med and (~ok).any():
        col[~ok] = orta_renk(p[~ok][:, 1], p[~ok][:, 2])
    return np.clip(col, 0, 255), lobh, dkh
_rs = np.random.RandomState(4)
_G = [ndi.zoom(_rs.randn(14, 14, 14), 8, order=3) for _ in range(2)]
def _gur(p, k, g): return ndi.map_coordinates(g, ((p/k+10)*8).T, order=1, mode='mirror')
_bh = None
def beyincik(p, ust):
    """folia: peduculden yelpazelenen yapraklar; |x| buyudukce ayni eksende birlesir"""
    y, z = p[:, 1]+46., p[:, 2]+29.
    th = np.degrees(np.arctan2(z, -y))                       # 0 = arkaya, 90 = yukari
    x = np.abs(p[:, 0])
    th = th+1.5*_gur(p, 26., _G[0])
    st = np.clip(x/7., 0, 1)
    f = np.abs(((th/4.2+.15*_gur(p, 11., _G[1])) % 1)-.5)*2             # 1 = cizgi
    koyu = np.clip((f-.62)/.38, 0, 1)**1.5*np.clip((np.hypot(y, z)-5)/9, 0, 1)
    col = np.where(ust[:, None], np.array(BEY_UST, float), np.array(BEY_ALT, float))
    v = np.clip((9.5-x)/2.5, 0, 1)
    v = v*((th > -115) & (th < 150))
    col = col*(1-.65*v[:, None])+np.array(VERMIS, float)*.65*v[:, None]
    g = 1-.36*koyu
    # ana fissurler: primer (ust), yatay, prepiramidal
    for a, w, s in ((62+.18*x, 1.7, .55), (2-.1*x, 2.0, .62), (-58, 1.5, .5), (-28+.0*x, 1.0, .35), (28, 1.0, .30)):
        g *= 1-s*np.exp(-((th-a)/w)**2)
    g *= 1-.28*np.exp(-((x-9.2)/1.1)**2)*((th > -115) & (th < 150))*np.clip(.4+.6*(np.abs(th) < 120), 0, 1)
    return np.clip(col*g[:, None]+(1-g[:, None])*np.array([60, 30, 70.])*.35, 0, 255)
def sap(p, r, N):
    col = np.array([SAPR.get(int(k), TEMAS) for k in np.unique(r)], float)[np.searchsorted(np.unique(r), r)]
    x, y, z = p.T; g = np.ones(len(p)); ax = np.abs(x)
    on = N[:, 1] > -.2
    po = (r == 11) & on
    g = np.where(po, 1-.16*np.clip((np.abs(((z+.018*x**2+.5*_gur(p, 12., _G[0]))/1.9 % 1)-.5)*2-.55)/.45, 0, 1), g)
    g = np.where(po, g*(1-.32*np.exp(-(x/1.5)**2)), g)                 # baziler oluk
    me = (r == 12) & on
    g = np.where(me, g*(1-.5*np.exp(-(x/.7)**2))*(1-.28*np.exp(-((ax-4.6+.04*(z+50))/.8)**2)), g)   # on median fissur, preolivar oluk
    ol_ = ((ax-9.0)/3.4)**2+((z+51)/5.0)**2
    g = np.where(me & (ol_ < 1.4), g*(1.10-.30*np.clip((ol_-.75)/.4, 0, 1)), g)                     # oliva
    mi = (r == 10) & on
    g = np.where(mi, g*(1-.45*np.exp(-((ax)/1.8)**2))*(1-.10*np.clip((np.abs(((x+.15*z)/1.7 % 1)-.5)*2-.6)/.4, 0, 1)), g)  # krura serebri
    ar = (r == 12) & ~on
    g = np.where(ar, g*(1-.35*np.exp(-(x/.7)**2))*(1-.2*np.exp(-((ax-3)/.6)**2)), g)
    mk = (r == 10) & ~on                                                # kollikuluslar
    for cx, cz in ((4.5, -11.3), (4.2, -16.0)):
        q = ((ax-cx)/3.2)**2+((z-cz)/2.1)**2
        g = np.where(mk & (q < 1.5), g*(1.12-.35*np.clip((q-.7)/.5, 0, 1)), g)
    return np.clip(col*g[:, None], 0, 255)

class Renkci:
    """(modul) facet yuzeyindeki noktalar icin renk; puruzsuz isin yonu icin kose normalleri"""
    def __init__(s, mod, C):
        s.mod, s.C = mod, C
        s.mesh = trimesh.Trimesh(C.P, C.F, process=False)
        # M ve Y haricindeki yuzlerden kose normalleri
        w = s.mesh.area_faces*(np.isin(C.R, [0, 1, 2, 3]) if mod == 'hem' else 1)
        VN = np.zeros_like(C.P)
        for c in range(3): np.add.at(VN, C.F[:, c], s.mesh.face_normals*w[:, None])
        s.VN = VN/np.maximum(np.linalg.norm(VN, axis=1), 1e-9)[:, None]
    def __call__(s, p, tri):
        """p: model mm, tri: ucgen indeksi"""
        C = s.C; r = C.R[tri]; col = np.tile(np.array(TEMAS, float), (len(p), 1)); ham = p/OL
        if s.mod == 'hem':
            a = r < 4
            if a.any():
                b = trimesh.triangles.points_to_barycentric(s.mesh.triangles[tri[a]], p[a])
                d = (s.VN[C.F[tri[a]]]*b[:, :, None]).sum(1)+.35*s.mesh.face_normals[tri[a]]; d /= np.linalg.norm(d, axis=1)[:, None]
                col[a] = hemisfer(ham[a], d, r[a])[0]
            m = r == 4
            if m.any():
                d = np.tile([1., 0, 0], (m.sum(), 1)); col[m] = hemisfer(ham[m], d, None, True)[0]
        elif s.mod == 'bey':
            a = r < 2
            if a.any(): col[a] = beyincik(ham[a], r[a] == 0)
        elif s.mod == 'sap':
            a = r < 13
            if a.any(): col[a] = sap(ham[a], r[a], s.mesh.face_normals[tri[a]])
            e = r == 14
            if e.any(): col[e] = (250, 235, 215)
        return col
