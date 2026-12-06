"""Cokyuzlu -> duz parcalar: acinim, cakisma denetimi, kulakcik yerlestirme."""
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union
from shapely import prepare
from geometri import kenar_yuz, halka

class Cok:
    """yuzeyler (facet): esduzlemli ucgenler birlestirilmis"""
    def __init__(s, F, P, R, tol=0.35):
        s.P = np.asarray(P, float); s.F = np.asarray(F); s.R = np.asarray(R)
        n = np.cross(s.P[s.F[:, 1]]-s.P[s.F[:, 0]], s.P[s.F[:, 2]]-s.P[s.F[:, 0]]); n /= np.linalg.norm(n, axis=1)[:, None]
        E = kenar_yuz(s.F); par = list(range(len(s.F)))
        def bul(a):
            while par[a] != a: a = par[a]
            return a
        for e, (a, b) in E.items():
            if s.R[a] == s.R[b] and n[a]@n[b] > np.cos(np.radians(tol)): par[bul(a)] = bul(b)
        kok = [bul(i) for i in range(len(s.F))]; ks = sorted(set(kok)); no = {k: i for i, k in enumerate(ks)}
        s.yuz2fac = np.array([no[k] for k in kok])
        s.fac = []; s.fR = []; s.fN = []
        for i in range(len(ks)):
            T = s.F[s.yuz2fac == i]; s.fac.append(halka(T) if len(T) > 1 else [int(x) for x in T[0]])
            s.fR.append(int(s.R[s.yuz2fac == i][0])); s.fN.append(n[np.where(s.yuz2fac == i)[0][0]])
        s.kenar = {}
        for i, h in enumerate(s.fac):
            for a, b in zip(h, h[1:]+h[:1]): s.kenar.setdefault((min(a, b), max(a, b)), []).append(i)
        assert all(len(v) == 2 for v in s.kenar.values())
        # yerel 2B
        s.yer = []
        for h, N in zip(s.fac, s.fN):
            o = s.P[h[0]]; u = s.P[h[1]]-o; u /= np.linalg.norm(u); v = np.cross(N, u)
            s.yer.append({k: np.array([(s.P[k]-o)@u, (s.P[k]-o)@v]) for k in h})
    def dih(s, e):
        """+ dag (disbukey), - vadi ; derece"""
        a, b = s.kenar[e]; N = s.fN[a], s.fN[b]
        ang = np.degrees(np.arccos(np.clip(N[0]@N[1], -1, 1)))
        m = np.mean([s.P[k] for k in s.fac[b]], 0)   # b merkezinin a duzlemine gore konumu
        # yerel: kenara bitisik, b icinde
        h = s.fac[b]; i = h.index(e[0]); d = np.cross(N[1], s.P[h[(h.index(e[0])+1) % len(h)]]-s.P[e[0]])
        if h[(i+1) % len(h)] != e[1]: d = np.cross(N[1], s.P[e[0]]-s.P[e[1]])
        return -ang if d@N[0] > 0 else ang
    def alan(s, i): return Polygon([s.yer[i][k] for k in s.fac[i]]).area

def yerlestir(loc, e, q0, q1):
    """yerel 2B kosegenleri, e=(a,b) kenari (q0,q1)'e oturacak sekilde tasi"""
    a, b = loc[e[0]], loc[e[1]]
    za, zb, z0, z1 = [complex(*x) for x in (a, b, q0, q1)]
    r = (z1-z0)/(zb-za); r /= abs(r)
    return {k: np.array([(w := (complex(*x)-za)*r+z0).real, w.imag]) for k, x in loc.items()}

def buyut(C, kume, rng, stil, maxb=(178, 262)):
    """kume: facet listesi -> parcalar [{facet: {kose:2B}}], katlanan kenarlar"""
    kalan = set(kume); parcalar = []
    while kalan:
        bas = rng.choice(sorted(kalan)) if stil['bas'] == 0 else min(kalan, key=lambda i: sum(x in kalan for e in _ke(C, i) for x in C.kenar[e] if x != i)+rng.rand()*.5)
        yer = {bas: dict(C.yer[bas])}; kat = []; pol = {bas: Polygon([yer[bas][k] for k in C.fac[bas]])}
        kalan.discard(bas)
        aday = [(rng.rand(), bas, e) for e in _ke(C, bas)]
        while aday and len(yer) < stil['mx']:
            aday.sort(key=lambda q: q[0]); _, i, e = aday.pop(0)
            j = [x for x in C.kenar[e] if x != i][0]
            if j not in kalan: continue
            L = yerlestir(C.yer[j], e, yer[i][e[0]], yer[i][e[1]])
            pj = Polygon([L[k] for k in C.fac[j]]); pb = pj.buffer(-.02)
            kotu = any(pb.intersects(q) for q in pol.values())
            if not kotu:
                # yapistirma kulakcigi icin bosluk: katlanmayan ayni kenarlar dar aciyla yan yana kalmasin
                for (ka, kb) in _ke(C, j):
                    if (ka, kb) == e: continue
                    o = [x for x in C.kenar[(ka, kb)] if x != j][0]
                    if o in yer:
                        q = yer[o]; d = max(np.linalg.norm(L[ka]-q[ka]), np.linalg.norm(L[kb]-q[kb])); l = np.linalg.norm(C.P[ka]-C.P[kb])
                        if d < stil['bosluk']*l: kotu = True
            if kotu: continue
            B = np.array([p for q in list(yer.values())+[L] for p in q.values()]); w = np.ptp(B, axis=0)
            if max(w) > maxb[1] or min(w) > maxb[0]: continue
            yer[j] = L; pol[j] = pj; kat.append(e); kalan.discard(j)
            for e2 in _ke(C, j):
                k = [x for x in C.kenar[e2] if x != j][0]
                if k in kalan:
                    n = sum(x in yer for e3 in _ke(C, k) for x in C.kenar[e3] if x != k)
                    aday.append((rng.rand()*stil['rs']+stil['komsu']*n+stil['der']*len(yer)*.02, j, e2))
        parcalar.append(dict(yer=yer, kat=set(kat)))
    return parcalar
def _ke(C, i):
    h = C.fac[i]; return [(min(a, b), max(a, b)) for a, b in zip(h, h[1:]+h[:1])]

H = 6.0      # kulakcik yuksekligi (mm)
def ideal(L): h = min(H, L*.36); return h

def kulak_poly(p0, p1, dis, hedef=None, h=None, egim=55):
    """p0->p1 kenari, dis: disa birim normal. hedef: yapisacagi yuzun (kenara yansitilmis) cokgeni"""
    L = np.linalg.norm(p1-p0); u = (p1-p0)/L; h = h or ideal(L); k = h/np.tan(np.radians(egim))
    s = .25
    k = min(k, L*.38)
    T = Polygon([p0+u*s, p1-u*s, p1-u*(s+k)+dis*h, p0+u*(s+k)+dis*h])
    if hedef is not None: T = T.intersection(hedef)
    return T

def tek(T):
    if T.is_empty: return None
    if T.geom_type == 'Polygon': return T
    g = [q for q in T.geoms if q.geom_type == 'Polygon']
    return max(g, key=lambda q: q.area) if g else None

def kulaklar(C, parcalar, tercih=None, cift=None, hedef_k=True):
    """her kesik kenar ciftine bir kulakcik. Donus: {e: (parca, facet, Polygon, oran)}"""
    sahip = {f: pi for pi, p in enumerate(parcalar) for f in p['yer']}
    govde = [unary_union([Polygon([p['yer'][f][k] for k in C.fac[f]]).buffer(.01) for f in p['yer']]) for p in parcalar]
    ek = [[] for _ in parcalar]; sonuc = {}
    isler = []
    for e, (a, b) in C.kenar.items():
        if sahip.get(a) is None or sahip.get(b) is None: continue
        if sahip[a] == sahip[b] and e in parcalar[sahip[a]]['kat']: continue
        isler.append(e)
    def aday(e, f):
        pi = sahip[f]; y = parcalar[pi]['yer'][f]; h = C.fac[f]
        i = h.index(e[0]); a, b = (e[0], e[1]) if h[(i+1) % len(h)] == e[1] else (e[1], e[0])
        p0, p1 = y[a], y[b]; u = (p1-p0)/np.linalg.norm(p1-p0); d = np.array([u[1], -u[0]])
        o = [x for x in C.kenar[e] if x != f][0]
        L = yerlestir(C.yer[o], (a, b), p0, p1)        # komsu yuz ayni duzlemde: kulakcigin yapisacagi alan
        hed = Polygon([L[k] for k in C.fac[o]]).buffer(-.35)
        ser = LineString([p0, p1]).buffer(.6, cap_style=2)
        T = kulak_poly(p0, p1, d, unary_union([hed, ser]) if hedef_k else None)
        tam = kulak_poly(p0, p1, d).area
        eng = [govde[pi]]+[q for q in ek[pi] if q.distance(T) < 1]
        T = T.difference(unary_union(eng).buffer(.35)) if True else T
        # kenarla temasi koru
        ser2 = LineString([p0+u*.6, p1-u*.6]).buffer(.5, cap_style=2).difference(govde[pi])
        T = tek(T.union(tek(ser2.difference(unary_union([q for q in ek[pi]]+[Point(0, 1e6)]).buffer(.3))) or Polygon()) ) if not T.is_empty else None
        if T is None or T.is_empty: return None, 0.
        T = tek(T.buffer(-.3).buffer(.3).union(T.buffer(0))) if False else T
        return T, min(1., T.area/tam)
    ilk = {e: max(aday(e, f)[1] for f in C.kenar[e]) for e in isler}
    for e in sorted(isler, key=lambda e: ilk[e]):
        a, b = C.kenar[e]; s = []
        for f in (a, b):
            T, o = aday(e, f)
            if T is None: continue
            p = o+(tercih(f, e) if tercih else 0)
            s.append((p, f, T, o))
        if not s: sonuc[e] = None; continue
        p, f, T, o = max(s, key=lambda q: q[0])
        sonuc[e] = (sahip[f], f, T, o); ek[sahip[f]].append(T)
    return sonuc

def puan(C, parcalar):
    K = kulaklar(C, parcalar); c = 0.
    for e, k in K.items():
        o = 0 if k is None else k[3]
        c += (1-o)**2*2+(8 if o < .30 else 0)+(2 if o < .45 else 0)
    for p in parcalar:
        n = len(p['yer']); c += 4.0+(2.5 if n < 5 else 0)+(6 if n < 3 else 0)
        # doluluk
        B = np.array([q for y in p['yer'].values() for q in y.values()]); A = sum(C.alan(f) for f in p['yer'])
        c += 1.2*(1-A/max(1, Polygon(B).convex_hull.area)) if len(B) > 3 else 0
    return c
