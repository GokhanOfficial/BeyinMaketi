"""Kulakciklar + numaralar + A4 yerlesimi -> yerlesim.pkl"""
import pickle, sys
from acinim import *
from veri_yukle import SAG
from shapely import affinity
from shapely.geometry import MultiPolygon
from scipy.signal import fftconvolve
from PIL import Image, ImageDraw
import trimesh
COK, out = pickle.load(open(SAG/'acinim.pkl', 'rb'))
AD = {('hem', (0,)): 'F', ('hem', (1,)): 'P', ('hem', (2,)): 'T', ('hem', (3,)): 'O', ('hem', (4,)): 'M', ('hem', (5,)): 'Y',
      ('bey', (0,)): 'C', ('bey', (1,)): 'D', ('bey', (2,)): 'E', ('sap', (10,)): 'K', ('sap', (11,)): 'N', ('sap', (12,)): 'V', ('sap', (13,)): 'U', ('sap', (14,)): 'A'}
KAPAK = {('hem', 4): .5, ('hem', 5): .9, ('bey', 2): .5, ('sap', 13): .5, ('sap', 14): .5}
parcalar = []
for mod in ('hem', 'bey', 'sap'):
    C = COK[mod]; liste = []
    for k, v in out.items():
        if k[0] != mod: continue
        for i, p in enumerate(v):
            ad = AD[k]+(str(i+1) if len(v) > 1 else '')
            liste.append(dict(mod=mod, ad=ad, grup=k[1][0], yer=p['yer'], kat=p['kat']))
    assert sorted(f for p in liste for f in p['yer']) == list(range(len(C.fac)))
    K = kulaklar(C, liste, tercih=lambda f, e: KAPAK.get((mod, C.fR[f]), 0))
    oran = {e: (k[3] if k else 0) for e, k in K.items()}
    print(mod, 'parca', len(liste), 'kesik kenar', len(K), 'kulaksiz', sum(k is None for k in K.values()), 'en dusuk', sorted(np.round(list(oran.values()), 2))[:8])
    # numara: parca ciftine gore sirali
    sahip = {f: i for i, p in enumerate(liste) for f in p['yer']}
    sira = sorted(K, key=lambda e: tuple(sorted(sahip[f] for f in C.kenar[e]))+(tuple(C.P[list(e)].mean(0)@[0, 1, .2] for _ in range(1))))
    no = {e: i+1+(80 if mod == 'sap' else 0) for i, e in enumerate(sira)}
    for p in liste: p['kulak'] = {}; p['hedef'] = {}
    for e, k in K.items():
        pi, f, T, o = k; liste[pi]['kulak'][e] = (f, T, no[e])
        g = [x for x in C.kenar[e] if x != f][0]; liste[sahip[g]]['hedef'][e] = (g, no[e])
    parcalar += liste
# ------------ kaide (ayaklik): elips halka, ust kenari modelin alt profiline uyar
M = pickle.load(open(SAG/'model.pkl', 'rb')); OL = M['olcek']
hF, hP, _ = M['hem']; bF, bP, _ = M['bey']; sF, sP, _ = M['sap']
X = trimesh.Trimesh(np.vstack([hP, hP*[-1, 1, 1], bP, sP]), np.vstack([hF, hF[:, ::-1]+len(hP), bF+2*len(hP), sF+2*len(hP)+len(bP)]), process=False)
NK = 12; alt = 4; taban = sP[:, 2].min()-6
cy, ry, rx = -33*OL, 46*OL, 45*OL
ang = np.linspace(0, 2*np.pi, NK+1)+np.pi/NK
kose = np.stack([rx*np.cos(ang), cy+ry*np.sin(ang)], 1)
inter = trimesh.ray.ray_pyembree.RayMeshIntersector(X)
def alt_z(q):
    b = []
    for dx in (-.3, 0, .3):
        for dy in (-.3, 0, .3): b.append([q[0]+dx, q[1]+dy, -300])
    loc, ri, _ = inter.intersects_location(np.array(b), np.tile([0, 0, 1.], (9, 1)), multiple_hits=False)
    return loc[:, 2].min() if len(loc) else 60.
prof = []
for i in range(NK):
    prof.append([alt_z(kose[i]*(1-s)+kose[i+1]*s)-taban for s in np.linspace(0, 1, alt*3+1)])
print('kaide yukseklik', np.min(prof).round(1), np.max(prof).round(1), 'cevre', sum(np.linalg.norm(kose[i+1]-kose[i]) for i in range(NK)).round(0))
tavan = 38.
for yari in range(2):
    pan = []; x = 0; hd = []
    for i in range(yari*NK//2, (yari+1)*NK//2):
        w = np.linalg.norm(kose[i+1]-kose[i]); h = np.minimum(np.array(prof[i])-.3, tavan)
        pan.append((x, w, h)); x += w
    us = [];
    for x0, w, h in pan:
        us += [(x0+w*s, y) for s, y in zip(np.linspace(0, 1, len(h)), h)]
    for j in range(1, len(pan)):     # panel sinirinda ortak yukseklik
        pass
    g = Polygon([(0, 0), (x, 0)]+us[::-1]).buffer(0).simplify(.25)
    h0 = us[-1][1]
    kul = Polygon([(x, 0.5), (x, h0-.5), (x+8, h0-3.5), (x+8, 3.5)])
    parcalar.append(dict(mod='kaide', ad=f'S{yari+1}', grup=20, govde=g, kulakK=kul, kat_x=[q[0] for q in pan[1:]], kat_h=[min(q[2][0], pan[i][2][-1]) for i, q in enumerate(pan[1:])], x=x, kK=(0.5, h0-.5), yer={}))
pickle.dump((kose, prof, taban, tavan), open(SAG/'kaide.pkl', 'wb'))
# ------------ yerlesim
SAYFA_W, SAYFA_H = 210., 297.
ALAN = (9., 10., 201., 279.)         # x0,y0,x1,y1 (y yukari)
def dis_govde(p):
    if p['mod'] == 'kaide': return unary_union([p['govde'], p['kulakK']])
    C = COK[p['mod']]
    return unary_union([Polygon([y[k] for k in C.fac[f]]).buffer(.02) for f, y in p['yer'].items()]+[T.buffer(.02) for _, T, _ in p['kulak'].values()])
def dondur(p, aci):
    c, s = np.cos(np.radians(aci)), np.sin(np.radians(aci)); return np.array([[c, -s], [s, c]])
def raster(g, coz=1.):
    x0, y0, x1, y1 = g.bounds; w, h = int(np.ceil((x1-x0)*coz))+2, int(np.ceil((y1-y0)*coz))+2
    im = Image.new('1', (w, h)); d = ImageDraw.Draw(im)
    for q in (g.geoms if hasattr(g, 'geoms') else [g]):
        d.polygon([((a-x0)*coz+1, (b-y0)*coz+1) for a, b in q.exterior.coords], fill=1)
    return np.array(im), x0, y0
def paketle(liste, aciadim=15, sabit_aci=None):
    W, Hh = int(ALAN[2]-ALAN[0]), int(ALAN[3]-ALAN[1])
    sayfalar = []
    for p in sorted(liste, key=lambda p: -dis_govde(p).area if p['ad'] != 'M' else -1e9):
        g0 = dis_govde(p); en = None
        for si, s in enumerate(sayfalar+[None]):
            dolu = np.zeros((Hh, W), bool) if s is None else s
            for a in (sabit_aci or range(0, 360, aciadim)):
                g = affinity.rotate(g0, a, origin=(0, 0)).buffer(1.6)
                r, x0, y0 = raster(g)
                if r.shape[0] > Hh or r.shape[1] > W: continue
                cf = fftconvolve(dolu.astype(float), r[::-1, ::-1].astype(float), mode='valid') if dolu.any() else np.zeros((Hh-r.shape[0]+1, W-r.shape[1]+1))
                ok = np.argwhere(cf < .5)
                if len(ok) == 0: continue
                # ust-sol: en yuksek y once
                sk = (Hh-(ok[:, 0]+r.shape[0]))*1.0+ok[:, 1]*.35+r.shape[0]*.25
                k = sk.argmin()
                if en is None or sk[k] < en[0]: en = (sk[k], si, a, ok[k], r, x0, y0)
            if en is not None: break
        _, si, a, (oy, ox), r, x0, y0 = en
        if si == len(sayfalar): sayfalar.append(np.zeros((Hh, W), bool))
        sayfalar[si][oy:oy+r.shape[0], ox:ox+r.shape[1]] |= r
        p['sayfa'] = si; p['aci'] = a; p['kay'] = np.array([ALAN[0]+ox+1-x0, ALAN[1]+oy+1-y0])
    return len(sayfalar)
def uygula(p):
    Rm = dondur(p, p['aci']); t = p['kay']
    f2 = lambda q: Rm@np.asarray(q)+t
    tg = lambda g: affinity.affine_transform(g, [Rm[0, 0], Rm[0, 1], Rm[1, 0], Rm[1, 1], t[0], t[1]])
    if p['mod'] == 'kaide':
        p['govde'] = tg(p['govde']); p['kulakK'] = tg(p['kulakK']); p['katlar'] = [(f2((x, 0)), f2((x, h))) for x, h in zip(p['kat_x'], p['kat_h'])]
        p['katK'] = (f2((p['x'], p['kK'][0])), f2((p['x'], p['kK'][1]))); return
    p['yer'] = {f: {k: f2(q) for k, q in y.items()} for f, y in p['yer'].items()}
    p['kulak'] = {e: (f, tg(T), n) for e, (f, T, n) in p['kulak'].items()}
sayfalar = []
hem = [p for p in parcalar if p['mod'] == 'hem']; n1 = paketle(hem)
dig = [p for p in parcalar if p['mod'] in ('bey', 'sap')]; n2 = paketle(dig)
kai = [p for p in parcalar if p['mod'] == 'kaide']; n3 = paketle(kai, sabit_aci=[0, 90])
print('sayfa: hemisfer', n1, 'x2, beyincik+sap', n2, 'kaide', n3)
for p in parcalar: uygula(p)
# sag hemisfer aynasi
sag = []
for p in hem:
    q = dict(p); q['mod'] = 'hemR'
    q['yer'] = {f: {k: np.array([SAYFA_W-x[0], x[1]]) for k, x in y.items()} for f, y in p['yer'].items()}
    q['kulak'] = {e: (f, affinity.affine_transform(T, [-1, 0, 0, 1, SAYFA_W, 0]), n) for e, (f, T, n) in p['kulak'].items()}
    q['sayfa'] = p['sayfa']+n1; sag.append(q)
for p in dig: p['sayfa'] += 2*n1
for p in kai: p['sayfa'] += 2*n1+n2
hepsi = hem+sag+dig+kai
pickle.dump((COK, hepsi, 2*n1+n2+n3), open(SAG/'yerlesim.pkl', 'wb'))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N = 2*n1+n2+n3; fig, ax = plt.subplots(1, N, figsize=(5*N, 7.2))
for a in ax: a.add_patch(plt.Rectangle((0, 0), 210, 297, fill=False)); a.set_aspect('equal'); a.axis('off')
for p in hepsi:
    A = ax[p['sayfa']]
    if p['mod'] == 'kaide':
        for g, c in ((p['govde'], '#ddd'), (p['kulakK'], '#8c8')): A.fill(*np.array(g.exterior.coords).T, fc=c, ec='k', lw=.5)
        continue
    C = COK[p['mod'].rstrip('R')]
    for f, y in p['yer'].items(): q = np.array([y[k] for k in C.fac[f]]); A.fill(q[:, 0], q[:, 1], fc='#ddd', ec='k', lw=.4)
    for f, T, n in p['kulak'].values(): A.fill(*np.array(T.exterior.coords).T, fc='#8c8', ec='k', lw=.4)
    c = np.mean([q for y in p['yer'].values() for q in y.values()], 0); A.text(*c, p['ad'])
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=45)
