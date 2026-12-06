import pickle, sys
from pdf_ortak import *
from acinim import *
from doku import *
from doku import _pm, _dk, _adlar, _d, _o
from shapely.geometry import box
from shapely import affinity
from shapely.ops import polylabel
COK, hepsi, NS = pickle.load(open(SAG/'yerlesim.pkl', 'rb'))
CIK = str(KOK/'cikti/Beyin_Maketi_Sablon_A4.pdf')
GIR = [('superiorfrontal', 'Süperior frontal girus', 0), ('caudalmiddlefrontal+rostralmiddlefrontal', 'Orta frontal girus', 0), ('parsopercularis+parstriangularis', 'İnferior frontal girus', 0),
       ('precentral', 'Presantral girus', 0), ('lateralorbitofrontal', 'Orbital giruslar', 0), ('postcentral', 'Postsantral girus', 1), ('superiorparietal', 'Süperior parietal lobül', 1),
       ('supramarginal', 'Supramarjinal girus', 1), ('inferiorparietal', 'Angüler girus', 1), ('superiortemporal', 'Süperior temporal girus', 2), ('middletemporal', 'Orta temporal girus', 2),
       ('inferiortemporal', 'İnferior temporal girus', 2), ('fusiform', 'Fuziform girus', 2), ('parahippocampal', 'Parahipokampal girus', 2), ('lateraloccipital', 'Lateral oksipital girus', 3),
       ]
MED = [('superiorfrontal', 'Süperior frontal girus (medial)'), ('paracentral', 'Parasantral lobül'), ('precuneus', 'Prekuneus'), ('cuneus', 'Kuneus'), ('lingual', 'Lingual girus'), ('posteriorcingulate', 'Singulat girus'), ('rostralanteriorcingulate', 'Singulat girus'), ('medialorbitofrontal', 'Girus rektus')]
LOBB = {0: 'FRONTAL LOB', 1: 'PARİETAL LOB', 2: 'TEMPORAL LOB', 3: 'OKSİPİTAL LOB'}
RN = {k: trimesh.Trimesh(COK[k].P, COK[k].F, process=False) for k in COK}
def govde(p):
    if p['mod'] == 'kaide': return p['govde']
    C = COK[p['mod'].rstrip('R')]
    return unary_union([Polygon([y[k] for k in C.fac[f]]).buffer(.02) for f, y in p['yer'].items()])
def es(p, f):
    """facet f uzerinde 3B->2B afin"""
    C = COK[p['mod'].rstrip('R')]; h = C.fac[f]; y = p['yer'][f]
    A = C.P[h]; B = np.array([y[k] for k in h]); o = A.mean(0); ob = B.mean(0)
    Mx = np.linalg.lstsq(A-o, B-ob, rcond=None)[0]
    return lambda q: (q-o)@Mx+ob, lambda d: d@Mx
def metin_yeri(g, dolu, pt, yon, s, puntolar, font='B', dis=14):
    a0 = np.degrees(np.arctan2(yon[1], yon[0]))
    for pn in puntolar:
        w, h = gen(s, pn, font)+1.2, pn*.3528*.95+.5
        en = None
        for dr in np.arange(0, dis, 1.5):
            for th in (np.arange(0, 360, 30) if dr else [0]):
                c = pt+dr*np.array([np.cos(np.radians(th)), np.sin(np.radians(th))])
                for da in (0, 15, -15, 30, -30, 50, -50, 75, -75):
                    sk = dr+abs(da)*.10
                    if en is not None and sk >= en[0]: continue
                    r = affinity.rotate(affinity.translate(box(-w/2, -h/2, w/2, h/2), *c), a0+da, origin=tuple(c))
                    if g.contains(r) and not r.intersects(dolu): en = (sk, c, a0+da, r)
        if en: return pn, en[1], en[2], en[3]
    return None
c = canvas.Canvas(CIK, pagesize=(210*mm, 297*mm), pageCompression=1)
c.setTitle('3B Kağıt Beyin Maketi – A4 Şablon'); c.setSubject('Kes – katla – yapıştır; %100 ölçekte yazdırın')
def lejant(c, s, baslik, alt):
    yazi(c, 9, 289.0, baslik, 11.5, font='B', ort=False)
    yazi(c, 9, 284.6, alt, 7.2, font='N', ort=False, renk=(.25, .25, .25))
    t = f'{s+1} / {NS}'; yazi(c, 201-gen(t, 11.5), 289.0, t, 11.5, ort=False)
    # olcek cubugu
    y = 285.2; x0 = 151
    c.setStrokeColorRGB(0, 0, 0); c.setLineWidth(.6); c.line(x0*mm, y*mm, (x0+50)*mm, y*mm)
    for k in range(0, 51, 10): c.line((x0+k)*mm, (y-.9)*mm, (x0+k)*mm, (y+.9)*mm)
    yazi(c, x0+25, 282.4, 'ölçek denetimi: tam 50 mm olmalı', 5.4, font='N')
    y = 6.2; x = 9
    for st, ad in ((KESIM, 'KES'), (DAG, 'DAĞ KATI (sırt)'), (VADI, 'VADİ KATI (oluk)')):
        cizgi(c, (x, y), (x+13, y), st, hale=False); yazi(c, x+14.5, y-.8, ad, 6.6, font='N', ort=False); x += 16.5+gen(ad, 6.6, 'N')+4
    yol(c, [(x, y-1.3), (x+1.6, y+1.6), (x+8.4, y+1.6), (x+10, y-1.3)], KULAK_R, KESIM); yazi(c, x+5, y+.2, '12', 5.4)
    t = 'YAPIŞTIRMA KULAKÇIĞI: aynı numaralı kenarın arkasına'; yazi(c, x+11.5, y-.8, t, 6.6, font='N', ort=False)
BAS = {}
for s in range(NS):
    mods = {p['mod'] for p in hepsi if p['sayfa'] == s}; ads = sorted(p['ad'] for p in hepsi if p['sayfa'] == s)
    if 'hem' in mods: b = 'SOL HEMİSFER'
    elif 'hemR' in mods: b = 'SAĞ HEMİSFER'
    elif 'bey' in mods: b = 'BEYİNCİK VE BEYİN SAPI'
    else: b = 'SERGİ AYAĞI (isteğe bağlı)'
    lejant(c, s, b, 'Parçalar: '+' · '.join(ads)+'     |  A4, %100 (gerçek boyut), 160–200 g/m² kâğıt')
    if not mods <= {'kaide'}: c.drawImage(ImageReader(str(SAG/f'sayfa_{s}.png')), 0, 0, 210*mm, 297*mm, mask='auto')
    for p in [q for q in hepsi if q['sayfa'] == s]:
        if p['mod'] == 'kaide':
            yol(c, p['govde'].exterior.coords, (.95, .95, .95), KESIM); yol(c, p['kulakK'].exterior.coords, KULAK_R, KESIM)
            cizgi(c, *p['katK'], dict(renk=(1, 1, 1), kal=1.0, des=None), hale=False)
            for a, b_ in p['katlar']: cizgi(c, a, b_, DAG)
            cizgi(c, *p['katK'], DAG); q = p['govde'].representative_point()
            x0, y0, x1, y1 = p['govde'].bounds
            yazi(c, (x0+x1)/2, y0+5, f"{p['ad']}  (alt kenar masaya oturur)", 7, aci=0 if x1-x0 > y1-y0 else 90)
            q = p['kulakK'].centroid; yazi(c, q.x, q.y, 'S1–S2', 5, aci=90 if x1-x0 > y1-y0 else 0)
            continue
        mod = p['mod'].rstrip('R'); C = COK[mod]; sag = p['mod'] == 'hemR'; g = govde(p); dolu = []
        # kulakciklar
        for e, (f, T, n) in p['kulak'].items():
            T2 = T.difference(g)
            T2 = tek(T2); yol(c, T2.exterior.coords, KULAK[p['mod']], KESIM)
        # sinir ve katlar
        for f, y in p['yer'].items():
            h = C.fac[f]
            for a, b_ in zip(h, h[1:]+h[:1]):
                e = (min(a, b_), max(a, b_)); dh = C.dih(e); st = DAG if dh > 0 else VADI
                if e in p['kat']:
                    o = [q for q in C.kenar[e] if q != f][0]
                    if o < f or abs(dh) < 1.0: continue
                    cizgi(c, y[a], y[b_], st)
                elif e in p['kulak'] and p['kulak'][e][0] == f: cizgi(c, y[a], y[b_], st)
                else: cizgi(c, y[a], y[b_], KESIM)
        # numaralar
        for e, (f, T, n) in p['kulak'].items():
            q = T.difference(g.buffer(.3)); q = tek(q); y = p['yer'][f]
            d = y[e[1]]-y[e[0]]; a = np.degrees(np.arctan2(d[1], d[0])); a = (a+90) % 180-90
            m = q.centroid; mh = min(5.6, max(3.6, q.area/np.linalg.norm(d)/.3528*1.0))
            yazi(c, m.x, m.y, str(n), mh, aci=a)
        for e, (f, n) in p['hedef'].items():
            y = p['yer'][f]; h = C.fac[f]; d = y[e[1]]-y[e[0]]; L = np.linalg.norm(d); a = np.degrees(np.arctan2(d[1], d[0])); a = (a+90) % 180-90
            mid = (y[e[0]]+y[e[1]])/2; nn = np.array([-d[1], d[0]])/L; cen = np.mean([y[k] for k in h], 0)
            if nn@(cen-mid) < 0: nn = -nn
            pn = 5.0 if L > 11 else 4.2; q = mid+nn*1.75
            yazi(c, *q, str(n), pn, aci=a, hale=1.0); dolu.append(Point(*q).buffer(1.7))
        dolu = unary_union(dolu) if dolu else Point(0, 1e5)
        # parca adi
        gi = g.buffer(-.6); ad = ('SAĞ ' if sag else 'SOL ' if mod == 'hem' else '')+p['ad']
        GORDUM = []
        def koy(pt, yon, s_, pun, font='B', renk=(0, 0, 0), dis=14):
            global dolu
            r = metin_yeri(gi, dolu, np.asarray(pt), np.asarray(yon), s_, pun, font, dis)
            if r is None: return False
            yazi(c, *r[1], s_, r[0], aci=r[2], font=font, hale=1.1, renk=renk); dolu = unary_union([dolu, r[3]]); return True
        yon_lat = np.array([0, 1., 0]) if sag else np.array([0, -1., 0])
        if mod == 'hem' and p['grup'] < 4:
            ms = RN['hem']
            cp = np.array([C.P[C.fac[f]].mean(0) for f in p['yer']]); fs = list(p['yer'])
            def ypt(pt3):
                i = np.linalg.norm(cp-pt3, axis=1).argmin(); f = fs[i]; af, ad_ = es(p, f); return af(cp[i]*.5+pt3*.5), ad_(yon_lat), np.linalg.norm(cp[i]-pt3)
            ana = cp[np.linalg.norm(cp-cp.mean(0), axis=1).argmin()]
            pt, yn, _ = ypt(ana)
            if not koy(pt, yn, f"{LOBB[p['grup']]} · {ad}", (8, 7, 6.2, 5.6), dis=60): koy(pt, yn, ad, (8, 7, 6), dis=60)
            for rg, s_, lb in GIR:
                if lb != p['grup']: continue
                ks = [_adlar.index(k) for k in rg.split('+')]; vv = _pm.vertices[np.isin(_dk, ks)]*OL
                vv = vv[vv[:, 0] < -9] if rg == 'superiorfrontal' else vv
                fcs = cp; dd = cKDTree(vv).query(cp)[0]
                # bolgenin merkezine en yakin ve bolge icindeki facet
                m3 = vv[np.linalg.norm(vv-vv.mean(0), axis=1).argmin()]
                i = (dd*1.2+np.linalg.norm(cp-m3, axis=1)*.35).argmin()
                if dd[i] > 6: continue
                af, ad_ = es(p, fs[i]); ok = koy(af(cp[i]), ad_(yon_lat), s_, (5.6, 5.0, 4.5), font='I', dis=13)
                print(s, ad, s_, 'ok' if ok else '--')
        elif mod == 'hem' and p['grup'] == 4:
            f = list(p['yer'])[0]; af, ad_ = es(p, f); yn = ad_(-yon_lat)
            for rg, s_ in MED:
                vv = _pm.vertices[_dk == _adlar.index(rg)]; vv = vv[vv[:, 0] > -12]*OL; m3 = vv.mean(0); m3 = vv[np.linalg.norm(vv-m3, axis=1).argmin()]; m3[0] = 0
                if rg == 'superiorfrontal': m3 = np.array([0, 38., 46.])*OL
                koy(af(m3), yn, s_, (6, 5.4, 4.8), font='I', dis=16)
            for s_, y_, z_ in (('Korpus kallozum', -8, 29), ('Lateral ventrikül', 8, 17), ('Talamus', -16, 8)):
                koy(af(np.array([0, y_, z_])*OL), yn, s_, (5.6, 5.0, 4.4), font='B', dis=6)
            koy(af(np.array([0, -40., 48.])*OL), yn, f'MEDİAL (İÇ) YÜZ · {ad}', (8, 7), dis=40)
        elif mod == 'hem': q = polylabel(g, .2); yazi(c, q.x, q.y+1.2, 'A', 12, hale=1); yazi(c, q.x, q.y-2.6, ad, 4.6, hale=.8)
        else:
            TRA = {0: 'BEYİNCİK (üst)', 1: 'BEYİNCİK (alt)', 10: 'MEZENSEFALON', 11: 'PONS', 12: 'MEDULLA OBLONGATA'}
            if p['grup'] in (2, 13): q = polylabel(g, .2); yazi(c, q.x, q.y+1.2, 'B' if p['grup'] == 2 else 'A', 12, hale=1); yazi(c, q.x, q.y-3.0, p['ad'], 5, hale=.8)
            elif p['grup'] == 14: q = polylabel(g, .2); yazi(c, q.x, q.y, p['ad'], 5, hale=.8)
            else:
                if p['grup'] == 11:
                    fb = [f for f in p['yer'] if C.P[C.fac[f]][:, 1].mean() < -38*OL and abs(C.P[C.fac[f]][:, 0].mean()) < .1 and C.fN[f][1] < -.8]
                    for f in fb:
                        q = np.mean([p['yer'][f][k] for k in C.fac[f]], 0); yazi(c, *q, 'B', 12, hale=1); dolu = unary_union([dolu, Point(*q).buffer(4)])
                q = polylabel(g, .2); kon = False
                for f in sorted(p['yer'], key=lambda f: -C.alan(f)):
                    y = p['yer'][f]; h = C.fac[f]; L = [(np.linalg.norm(y[a]-y[b_]), a, b_) for a, b_ in zip(h, h[1:]+h[:1])]; _, a, b_ = max(L); d = y[b_]-y[a]
                    if d[0] < 0: d = -d
                    if koy(np.mean([y[k] for k in h], 0), d, f"{TRA[p['grup']]} · {ad}", (6.5, 5.6, 5.0), dis=5): kon = True; break
                if not kon:
                    for pn in (6.5, 5, 4.2):
                        if koy((q.x, q.y), (1, 0), ad, (pn,), dis=40): break
    if 'T' in ads:            # renk anahtari
        x0, y0 = 12, 24
        yazi(c, x0, y0+14, 'Renk anahtarı', 8, ort=False)
        for i, (nm, rn) in enumerate((('Frontal lob', RENK[0]), ('Parietal lob', RENK[1]), ('Temporal lob', RENK[2]), ('Oksipital lob', RENK[3]), ('Beyincik', BEY_ALT), ('Beyin sapı', SAPR[11]), ('Temas yüzeyi (A, B)', TEMAS))):
            xx = x0+(i % 4)*47; yy = y0+7-(i//4)*7
            c.setFillColorRGB(*[k/255 for k in rn]); c.setStrokeColorRGB(0, 0, 0); c.setLineWidth(.3); c.rect(xx*mm, yy*mm, 6*mm, 4.5*mm, fill=1, stroke=1); yazi(c, xx+8, yy+1.2, nm, 7.5, font='N', ort=False)
    if b.startswith('SERGİ'):
        yazi(c, 105, 160, 'S1 ve S2’yi uç kulakçıklarından birbirine yapıştırıp 12 kenarlı halka yapın. S2’nin iki çukuru arkaya (beyinciğin altına) gelir.', 8, font='N')
    c.showPage()
c.save(); print(CIK)
