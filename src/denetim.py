"""Bagimsiz denetim: sablon gercekten birlesiyor mu? (yerlesim.pkl + PDF'in kendisi)"""
import pickle, sys
import numpy as np, trimesh, fitz
from shapely.geometry import Polygon, LineString
from shapely.ops import unary_union
from shapely.strtree import STRtree
from veri_yukle import SAG, KOK
from acinim import kulak_poly, tek, yerlestir
from geometri import kesis
COK, hepsi, NS = pickle.load(open(SAG/'yerlesim.pkl', 'rb')); MD = pickle.load(open(SAG/'model.pkl', 'rb'))
rap = []
def R(ad, ok, acik): rap.append((ad, ok, acik)); print(('GEÇTİ ' if ok else 'KALDI ')+f'{ad}: {acik}')
# 1) kati model
for m, ad in (('hem', 'hemisfer'), ('bey', 'beyincik'), ('sap', 'beyin sapı')):
    F, P, _ = MD[m]; t = trimesh.Trimesh(P, F, process=False)
    R(f'{ad} kapalı yüzey', t.is_watertight and t.euler_number == 2 and not kesis(P, F), f'{len(F)} üçgen, euler={t.euler_number}, öz kesişme={len(kesis(P, F))}')
hF, hP, _ = MD['hem']; bF, bP, _ = MD['bey']; sF, sP, _ = MD['sap']
def ik(A, a, B, b): return len(kesis(A, a, B, b))+len(kesis(B, b, A, a))
R('modüller iç içe geçmiyor', ik(hP, hF, bP, bF)+ik(hP, hF, sP-[0, 0, .05], sF)+ik(bP-[0, .05, 0], bF, sP, sF) == 0, 'hemisfer/beyincik/sap kesişim=0')
# ayak: agirlik merkezi destek alaninin icinde mi
from shapely.geometry import MultiPoint, Point
kose, prof, taban, tavan = pickle.load(open(SAG/'kaide.pkl', 'rb')); pts = []; A = 0; S = 0
for i in range(len(prof)):
    for s, h in zip(np.linspace(0, 1, len(prof[i])), prof[i]):
        if h <= tavan+.3: pts.append(kose[i]*(1-s)+kose[i+1]*s)
hl = MultiPoint(pts).convex_hull
for P, F in ((hP, hF), (hP*[-1, 1, 1], hF), (bP, bF), (sP, sF)):
    t = trimesh.Trimesh(P, F, process=False); A += t.area; S = S+t.triangles_center.T@t.area_faces
cm = S/A; R('sergi ayağı dengesi', hl.contains(Point(cm[:2])), f'ağırlık merkezi destek alanının {hl.exterior.distance(Point(cm[:2])):.0f} mm içinde; maket ≈ {A/1e6*250:.0f} g')
# 2) her yuz bir kez, 2B<->3B kongruans
enb = 0
for mod in ('hem', 'hemR', 'bey', 'sap'):
    C = COK[mod.rstrip('R')]; ps = [p for p in hepsi if p['mod'] == mod]
    fs = sorted(f for p in ps for f in p['yer']); assert fs == list(range(len(C.fac))), mod
    for p in ps:
        for f, y in p['yer'].items():
            h = C.fac[f]
            for i in range(len(h)):
                for j in range(i): enb = max(enb, abs(np.linalg.norm(y[h[i]]-y[h[j]])-np.linalg.norm(C.P[h[i]]-C.P[h[j]])))
            A = Polygon([y[k] for k in h]).exterior.is_ccw; assert A == (mod != 'hemR')
R('her yüz tam bir kez, ölçü korunuyor', enb < .05, f'en büyük köşe-köşe uzunluk farkı {enb:.4f} mm')
# 3) kenar eslesmesi
kt = 0; tb = 0; fark = 0
for mod in ('hem', 'hemR', 'bey', 'sap'):
    C = COK[mod.rstrip('R')]; ps = [p for p in hepsi if p['mod'] == mod]; nolar = {}
    for e in C.kenar:
        kat = sum(e in p['kat'] for p in ps); kl = [(p, p['kulak'][e]) for p in ps if e in p['kulak']]; hd = [(p, p['hedef'][e]) for p in ps if e in p['hedef']]
        if kat: assert kat == 1 and not kl and not hd; kt += 1; continue
        assert len(kl) == 1 and len(hd) == 1 and kl[0][1][2] == hd[0][1][1] and {kl[0][1][0], hd[0][1][0]} == set(C.kenar[e])
        n = hd[0][1][1]; assert n not in nolar; nolar[n] = e; tb += 1
        a = np.linalg.norm(np.subtract(*[kl[0][0]['yer'][kl[0][1][0]][k] for k in e])); b = np.linalg.norm(np.subtract(*[hd[0][0]['yer'][hd[0][1][0]][k] for k in e])); fark = max(fark, abs(a-b))
R('kenar eşleşmesi', fark < .05, f'{kt} katlama kenarı, {tb} yapıştırma kenarı; her birinde tek kulakçık+tek hedef+eşsiz numara; en büyük boy farkı {fark:.4f} mm')
# 4) yeniden katlama: yalniz 2B sekil + kat acisi
def don(eks, ac, o, X): 
    k = eks/np.linalg.norm(eks); v = X-o; return o+v*np.cos(ac)+np.cross(k, v)*np.sin(ac)+np.outer(v@k, k)*(1-np.cos(ac))
enk = 0; ens = 0
for mod in ('hem', 'bey', 'sap'):
    C = COK[mod]; ps = [p for p in hepsi if p['mod'] == mod]; konum = {}
    for p in ps:
        f0 = next(iter(p['yer'])); G = {f0: {k: np.r_[q, 0.] for k, q in p['yer'][f0].items()}}; yig = [f0]
        while yig:
            f = yig.pop(); h = C.fac[f]
            for a, b in zip(h, h[1:]+h[:1]):
                e = (min(a, b), max(a, b))
                if e not in p['kat']: continue
                o = [x for x in C.kenar[e] if x != f][0]
                if o in G: continue
                # o'yu f duzlemine tasi (2B'den), sonra kat acisi kadar dondur
                Af = np.array([np.r_[p['yer'][f][k], 0, 1][:2] for k in h]); L = p['yer'][o]
                B3 = np.array([G[f][k] for k in h]); A0, B0 = p['yer'][f][a], G[f][a]
                i = 1; u2 = p['yer'][f][b]-A0; u3 = G[f][b]-B0; u2n = u2/np.linalg.norm(u2); u3n = u3/np.linalg.norm(u3)
                N3 = np.zeros(3)
                for q in range(len(h)): N3 += np.cross(G[f][h[q]]-B0, G[f][h[(q+1) % len(h)]]-B0)
                N3 /= np.linalg.norm(N3); w3 = np.cross(N3, u3n); w2 = np.array([-u2n[1], u2n[0]])
                X = {k: B0+((q-A0)@u2n)*u3n+((q-A0)@w2)*w3 for k, q in L.items()}
                ks = list(X); Y = don(u3n, np.radians(C.dih(e))*-1*-1, B0, np.array([X[k] for k in ks]))
                # yon: dag kati yuzu geriye (−N) buker
                z = (Y-B0)@N3; s_ = z[np.abs(z).argmax()] if len(z) else 0
                if C.dih(e)*s_ > 0: Y = don(u3n, -np.radians(C.dih(e)), B0, np.array([X[k] for k in ks]))
                G[o] = dict(zip(ks, Y)); yig.append(o)
        # gercek konuma kati hizala (Kabsch) ve hata
        A = np.array([q for f in G for q in G[f].values()]); B = np.array([C.P[k] for f in G for k in G[f]])
        ca, cb = A.mean(0), B.mean(0); U, S, Vt = np.linalg.svd((A-ca).T@(B-cb)); D = np.diag([1, 1, np.linalg.det(Vt.T@U.T)]); Rm = Vt.T@D@U.T
        er = np.linalg.norm((A-ca)@Rm.T+cb-B, axis=1).max(); enk = max(enk, er)
        for f in G:
            for k in G[f]: konum.setdefault(k, []).append((G[f][k]-ca)@Rm.T+cb)
    ens = max(ens, max(np.ptp(np.array(v), axis=0).max() for v in konum.values()))
R('yeniden katlama benzetimi', enk < .3, f'düz parça + kat açısı → 3B model; en büyük sapma {enk:.3f} mm, dikişlerde en büyük açıklık {ens:.3f} mm')
# 5) cakismalar
kot = 0; enm = 9
for s in range(NS):
    ps = [p for p in hepsi if p['sayfa'] == s]; gov = []
    for p in ps:
        if p['mod'] == 'kaide': gov.append(unary_union([p['govde'], p['kulakK']])); continue
        C = COK[p['mod'].rstrip('R')]; pol = [Polygon([y[k] for k in C.fac[f]]) for f, y in p['yer'].items()]
        for i in range(len(pol)):
            for j in range(i): kot += pol[i].intersection(pol[j]).area > .02
        g = unary_union([q.buffer(.01) for q in pol]); T = [t.difference(g) for _, t, _ in p['kulak'].values()]
        for i in range(len(T)):
            for j in range(i): kot += T[i].intersection(T[j]).area > .05
        for (e, (f, t, n)) in p['kulak'].items(): kot += t.intersection(g).area > max(1.2, .08*t.area)
        gov.append(unary_union([g]+[t for _, t, _ in p['kulak'].values()]))
    for i in range(len(gov)):
        for j in range(i): enm = min(enm, gov[i].distance(gov[j])); kot += gov[i].intersects(gov[j])
        x0, y0, x1, y1 = gov[i].bounds; assert x0 > 7 and y0 > 9 and x1 < 203 and y1 < 281.5, (s, gov[i].bounds)
R('düzlemde çakışma yok', kot == 0, f'yüz/kulakçık/parça çakışması={kot}; parçalar arası en az {enm:.1f} mm; kenar boşluğu ≥7 mm')
# 6) kulakcik hedef yuze sigiyor
tas = 0; alan = []
for p in hepsi:
    if p['mod'] == 'kaide': continue
    C = COK[p['mod'].rstrip('R')]
    for e, (f, T, n) in p['kulak'].items():
        o = [x for x in C.kenar[e] if x != f][0]; y = p['yer'][f]; h = C.fac[f]
        loc = {k: v*([-1, 1] if p['mod'] == 'hemR' else [1, 1]) for k, v in C.yer[o].items()}
        L = yerlestir(loc, e, y[e[0]], y[e[1]]); hed = Polygon([L[k] for k in C.fac[o]])
        g = unary_union([Polygon([y2[k] for k in C.fac[f2]]).buffer(.01) for f2, y2 in p['yer'].items()])
        d = T.difference(g).difference(hed.buffer(.05)).area; tas += d > .6; alan.append(T.area)
R('kulakçıklar hedef yüzün sınırını aşmıyor', tas == 0, f'{len(alan)} kulakçık, aşan={tas}, alan {min(alan):.0f}–{max(alan):.0f} mm² (ortanca {np.median(alan):.0f})')
# 7) PDF
doc = fitz.open(str(KOK/'cikti/Beyin_Maketi_Sablon_A4.pdf')); mm = 72/25.4
olc = all(abs(pg.rect.width/mm-210) < .05 and abs(pg.rect.height/mm-297) < .05 for pg in doc)
eks = 0; top = 0
for s in range(NS):
    seg = []
    for d in doc[s].get_drawings():
        for it in d['items']:
            if it[0] == 'l': seg.append((it[1].x/mm, 297-it[1].y/mm, it[2].x/mm, 297-it[2].y/mm))
    seg = np.array(seg); seg = np.vstack([seg, seg[:, [2, 3, 0, 1]]])
    from scipy.spatial import cKDTree
    tr = cKDTree(seg)
    for p in [q for q in hepsi if q['sayfa'] == s and q['mod'] != 'kaide']:
        C = COK[p['mod'].rstrip('R')]
        for f, y in p['yer'].items():
            h = C.fac[f]
            for a, b in zip(h, h[1:]+h[:1]):
                e = (min(a, b), max(a, b))
                if e in p['kat'] and abs(C.dih(e)) < 1: continue
                top += 1; eks += tr.query(np.r_[y[a], y[b]])[0] > .02
R('PDF vektör çizgileri', olc and eks == 0, f'{len(doc)} sayfa A4; {top} yüz kenarının hepsi PDF’te doğru koordinatta (eksik={eks})')
dpi = [round(i[2]/(210/25.4)) for pg in doc for i in pg.get_images()]; R('baskı çözünürlüğü', min(dpi) >= 300, f'doku {min(dpi)} dpi, çizgiler/yazılar vektör')
print('kucuk kenar', min(np.linalg.norm(C.P[a]-C.P[b]) for C in COK.values() for a, b in C.kenar).round(1))
open(KOK/'cikti/denetim_raporu.txt', 'w').write('\n'.join(('GEÇTİ ' if o else 'KALDI ')+f'{a}: {c}' for a, o, c in rap)+'\n')
