import pickle, sys, time
from multiprocessing import Pool
from acinim import *
from veri_yukle import SAG
M = pickle.load(open(SAG/'model.pkl', 'rb'))
COK = {k: Cok(*M[k]) for k in ('hem', 'bey', 'sap')}
def is_(a):
    ad, gr, toh, sure = a
    C = COK[ad]; kume = [i for i in range(len(C.fac)) if C.fR[i] in gr and (ad != 'bey' or C.P[C.fac[i]].mean(0)[0] < 0)]
    rng = np.random.RandomState(toh); t0 = time.time(); en = (1e9, None); n = 0
    while time.time()-t0 < sure:
        stil = dict(bas=rng.randint(2), mx=rng.choice([20, 28, 60, 60]), bosluk=rng.choice([.12, .18, .25, .35]), rs=rng.choice([.3, 1, 2]), komsu=rng.choice([-1, -.5, 0, .5, 1]), der=rng.choice([-1, 0, 0, 1]))
        p = buyut(C, kume, rng, stil)
        if len(p) > 9: continue
        s = puan(C, p); n += 1
        if s < en[0]: en = (s, p, stil)
    return en+(n,)
if __name__ == '__main__':
    sure = float(sys.argv[2]); out = {}
    gruplar = [('hem', (0,)), ('hem', (1,)), ('hem', (2,)), ('hem', (3,)), ('bey', (0,)), ('bey', (1,)), ('sap', (10,)), ('sap', (11,)), ('sap', (12,))]
    with Pool(12) as pool:
        for ad, gr in gruplar:
            r = pool.map(is_, [(ad, gr, t, sure) for t in range(12)])
            b = min(r, key=lambda q: q[0]); out[(ad, gr)] = b[1]
            if ad == 'bey':          # sag yari = sol yarinin aynasi
                C = COK[ad]; ay = [int(np.linalg.norm(C.P*[-1, 1, 1]-p, axis=1).argmin()) for p in C.P]
                fs = {frozenset(h): i for i, h in enumerate(C.fac)}
                ek = []
                for p in b[1]:
                    y = {fs[frozenset(ay[k] for k in C.fac[f])]: {ay[k]: q*[-1, 1] for k, q in L.items()} for f, L in p['yer'].items()}
                    ek.append(dict(yer=y, kat={tuple(sorted((ay[a], ay[c]))) for a, c in p['kat']}))
                out[(ad, gr)] = b[1]+ek
            K = kulaklar(COK[ad], out[(ad, gr)]); o = [0 if k is None else k[3] for k in K.values()]
            print(ad, gr, 'puan', round(b[0], 1), 'deneme', sum(q[3] for q in r), 'parca', [len(p['yer']) for p in b[1]], 'kesik', len(o), 'oran min', np.sort(o)[:6].round(2), 'ort', np.mean(o).round(2), flush=True)
    for ad, r in (('hem', 4), ('hem', 5), ('bey', 2), ('sap', 13), ('sap', 14)):
        C = COK[ad]; out[(ad, (r,))] = [dict(yer={i: dict(C.yer[i])}, kat=set()) for i in range(len(C.fac)) if C.fR[i] == r]
        print(ad, r, 'yuzey', len(out[(ad, (r,))]))
    pickle.dump((COK, out), open(SAG/'acinim.pkl', 'wb'))
