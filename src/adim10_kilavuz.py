import sys, pickle
from pdf_ortak import *
from sahne import *
from doku import RENK, BEY_UST, BEY_ALT, SAPR, _pm, _dk, _adlar, KOK
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import Color
GD = SAG/'gorsel'; GD.mkdir(exist_ok=True)
CIK = str(KOK/'cikti/Beyin_Maketi_Montaj_Kilavuzu.pdf')
pdfmetrics.registerFontFamily('N', normal='N', bold='B', italic='I', boldItalic='B')
c = canvas.Canvas(CIK, pagesize=(210*mm, 297*mm)); c.setTitle('3B Kağıt Beyin Maketi – Montaj Kılavuzu')
ANA = (.36, .16, .42); GRI = (.35, .35, .38); sn = [0]
def par(x, y, w, s, punto=9, font='N', renk=(.12, .12, .14), ara=1.36):
    P_ = Paragraph(s, ParagraphStyle('p', fontName=font, fontSize=punto, leading=punto*ara, textColor=Color(*renk))); _, h = P_.wrap(w*mm, 400*mm); P_.drawOn(c, x*mm, y*mm-h); return y-h/mm
def sayfa_bas(b):
    sn[0] += 1
    if sn[0] > 1:
        c.showPage(); c.setFillColorRGB(*ANA); c.rect(0, 285*mm, 210*mm, 12*mm, fill=1, stroke=0); yazi(c, 15, 289, b, 13, ort=False, renk=(1, 1, 1))
        yazi(c, 15, 8, '3B Kağıt Beyin Maketi · Montaj Kılavuzu', 7, font='N', ort=False, renk=GRI); yazi(c, 195, 8, str(sn[0]), 8, renk=GRI)
def resim(im, x, y, w, hmax=None):
    """sol-ust (x,y); w x hmax kutuya sigdir; donus (x0,y0,w,h)"""
    h = w*im.shape[0]/im.shape[1]
    if hmax and h > hmax: w2 = w*hmax/h; x += (w-w2)/2; w, h = w2, hmax
    c.drawImage(ImageReader(Image.fromarray(im)), x*mm, (y-h)*mm, w*mm, h*mm); return x, y-h, w, h
def cip(x, y, s, renk=ANA):
    c.setFillColorRGB(*renk); c.circle(x*mm, y*mm, 3.4*mm, fill=1, stroke=0); yazi(c, x, y, s, 10, renk=(1, 1, 1))
def nolar(mod, A, B=None):
    """A ic dikisleri (B None) ya da A-B arasi numaralar -> {no: (kenar)}"""
    C = COK[mod]; A = set(A); r = {}
    for p in hepsi:
        if p['mod'] != mod: continue
        for e, (f, T, n) in p['kulak'].items():
            k = [q['ad'] for q in hepsi if q['mod'] == mod and any(x in q['yer'] for x in C.kenar[e] if x != f)]
            k = k[0]; i, j = p['ad'], k
            if B is None:
                if i == j and i in A: r[n] = e
            elif (i in A and j in B) or (j in A and i in B): r[n] = e
    return dict(sorted(r.items()))
def metin_no(r):
    ks = sorted(r); out = []; i = 0
    while i < len(ks):
        j = i
        while j+1 < len(ks) and ks[j+1] == ks[j]+1: j += 1
        out.append(str(ks[i]) if i == j else f'{ks[i]}–{ks[j]}' if j > i+1 else f'{ks[i]}, {ks[j]}'); i = j+1
    return ', '.join(out)
def uzeri(kutu, iz, gor, mod, r, kay=(0, 0, 0), sinir=40):
    C = COK[mod]; x0, y0, w, h = kutu
    for n, e in list(r.items())[:sinir]:
        q = C.P[list(e)].mean(0)+np.array(kay)
        if gor(q, 1.2)[0]:
            u, v = iz(q); yazi(c, x0+u*w, y0+v*h, str(n), 5.6, hale=1.6)
def adim(no, x, y, w, baslik, els, kam, metin, hmax=62, px=800, num=None):
    cip(x+3.6, y-4, str(no)); yazi(c, x+9, y-5.2, baslik, 10, ort=False)
    im, iz, gor = goruntu(els, *kam, px=px); k = resim(im, x, y-9.5, w, hmax)
    if num: uzeri(k, iz, gor, *num)
    return par(x, y-11.5-hmax, w, metin, 8.4)
HEM = ['F1', 'F2', 'F3', 'P1', 'P2', 'T', 'O']
H = lambda ads, **k: [eleman('hem', a, **k) for a in ads]
def N_(mod, A, B=None): return '<b>'+(metin_no(nolar(mod, A, B)) or '—')+'</b>'
tum = lambda: modul('hem')+modul('hemR')+modul('bey')+modul('sap')
# ------------------------------------------------------------------ 1 kapak
sayfa_bas('')
c.setFillColorRGB(*ANA); c.rect(0, 232*mm, 210*mm, 65*mm, fill=1, stroke=0)
yazi(c, 18, 268, 'İnsan Beyni', 34, ort=False, renk=(1, 1, 1)); yazi(c, 18, 255, '3B kağıt maket · montaj kılavuzu', 17, ort=False, font='N', renk=(1, 1, 1))
yazi(c, 18, 242, 'Sol ve sağ hemisfer · dört lob · beyincik · beyin sapı · yaklaşık doğal boyut (165 mm)', 9.5, ort=False, font='N', renk=(.93, .88, .95))
im, _, _ = goruntu(tum(), 208, 14, px=1500); resim(im, 25, 224, 160, 122)
for i, (a, e, t) in enumerate(((180, 0, 'soldan'), (90, 0, 'önden'), (270, 0, 'arkadan'), (270, 89.9, 'üstten'), (90, -89.9, 'alttan'))):
    im, _, _ = goruntu(tum(), a, e, px=520); resim(im, 12+i*37.8, 95, 34, 34); yazi(c, 29+i*37.8, 57, t, 8, font='N')
y = par(18, 48, 174, '<b>Set:</b> Beyin_Maketi_Sablon_A4.pdf – 5 sayfa maket + 1 sayfa isteğe bağlı sergi ayağı. <b>Bitmiş ölçü:</b> 165 × 127 × 145 mm (uzunluk × genişlik × yükseklik). '
    '<b>Parça:</b> hemisfer başına 9, beyincik 7, beyin sapı 5, ayak 2. <b>Tahminî süre:</b> 8–12 saat (birkaç oturum). <b>Düzey:</b> orta–ileri; beyin sapı küçük olduğu için en sona bırakın.', 9)
par(18, y-3, 174, 'Biçim, kıvrım deseni ve lob sınırları çizim değil, gerçek MR verisidir: FreeSurfer <i>fsaverage</i> (40 kişilik ortalama) korteks yüzeyi, Desikan–Killiany atlası ve aseg beyincik/beyin sapı etiketleri.', 8.4, renk=GRI)
# ------------------------------------------------------------------ 2 hazirlik
sayfa_bas('Başlamadan önce')
y = 278
yazi(c, 15, y, '1 · Yazdırma', 11.5, ort=False, renk=ANA)
y = par(15, y-3, 180, '• A4, <b>%100 / “Gerçek boyut”</b>. “Sayfaya sığdır” kapalı, tek yüz, renkli, yüksek kalite.<br/>• <b>160–200 g/m²</b> mat karton. 120 g altı eğilir, 220 g üstü küçük katları zorlaştırır.<br/>'
    '• Çıktıda sağ üstteki çubuğu cetvelle ölçün: <b>tam 50 mm</b>. Bütün sayfalar aynı ölçekte olmalı.', 9)
y -= 7; yazi(c, 15, y, '2 · Gereçler', 11.5, ort=False, renk=ANA)
y = par(15, y-3, 180, 'Maket bıçağı veya ince makas, metal cetvel, kesim altlığı, boş tükenmez kalem (kat izi için), cımbız, kürdan, beyaz tutkal (PVA) – kuruması yavaş olduğu için hizalamaya izin verir – ve isteğe bağlı çift taraflı bant.', 9)
y -= 7; yazi(c, 15, y, '3 · Çizgilerin anlamı', 11.5, ort=False, renk=ANA); y -= 9
def kat_resmi(x, y, vadi):
    """kesitten kat"""
    s = -1 if vadi else 1
    c.setLineWidth(2.2); c.setStrokeColorRGB(.85, .45, .42); p = c.beginPath(); p.moveTo(x*mm, (y-4*s)*mm); p.lineTo((x+14)*mm, (y+4*s)*mm); p.lineTo((x+28)*mm, (y-4*s)*mm); c.drawPath(p)
    yazi(c, x+14, y+(-7 if not vadi else 2.5), 'çizgi sırtta' if not vadi else 'çizgi olukta', 6.4, font='N')
for i, (st, ad, ac) in enumerate(((KESIM, 'KES', 'Düz siyah çizgi. Dış hattı, kulakçıklar dâhil, kesin. Renk taşma payı 0,8 mm’dir; bıçak çizginin üstünde yürür.'),
      (DAG, 'DAĞ KATI', 'Siyah kesik çizgi. Baskılı yüz size bakarken iki yanı geriye (aşağı) bükün; çizgi dışarıdaki sırtta kalır.'),
      (VADI, 'VADİ KATI', 'Kırmızı çizgi-nokta. İki yanı kendinize (yukarı) bükün; çizgi olukta kalır. Sylvius yarığı böyle oluşur.'))):
    x = 15+i*62; c.setStrokeColorRGB(.8, .8, .82); c.setLineWidth(.5); c.roundRect(x*mm, (y-45)*mm, 58*mm, 47*mm, 2*mm)
    cizgi(c, (x+5, y-4), (x+53, y-4), st, hale=False); yazi(c, x+29, y-10, ad, 9.5)
    if i: kat_resmi(x+15, y-20, i == 2)
    else:
        yol(c, [(x+18, y-25), (x+24, y-15), (x+40, y-17), (x+42, y-25)], (.96, .72, .68), KESIM)
    par(x+3, y-29.5, 52, ac, 7.2)
y -= 53; yazi(c, 15, y, '4 · Kulakçık ve numaralar', 11.5, ort=False, renk=ANA); y -= 5
# kulakcik semasi
yol(c, [(20, y-26), (24, y-6), (58, y-6), (62, y-26)], (.98, .81, .38), KESIM); yol(c, [(24, y-6), (28, y-.5), (54, y-.5), (58, y-6)], KULAK['hem'], KESIM); cizgi(c, (24, y-6), (58, y-6), DAG)
yazi(c, 41, y-3.2, '12', 8); yazi(c, 41, y-18, 'A parçası', 8, font='N')
yol(c, [(78, y-26), (74, y-6), (108, y-6), (112, y-26)], (.53, .77, .5), KESIM); yazi(c, 91, y-9.2, '12', 8, hale=1); yazi(c, 93, y-18, 'B parçası', 8, font='N'); yazi(c, 68, y-14, '+', 16)
par(120, y+1, 75, 'Her yapıştırma kenarının bir numarası vardır. Numara bir <b>kulakçıkta</b> ve bir <b>kenarda</b> geçer. Kulakçığın <b>baskılı</b> yüzüne ince tutkal sürün, aynı numaralı kenarın <b>arkasına</b> (boş yüz) sokun; iki kenar dıştan uç uca gelmeli. '
    'Kulakçığın dibindeki çizgi hangi kat ise (dağ/vadi) o yöne bükün.', 8.4)
par(120, y-25, 75, 'Kulakçık rengi: <b>yeşil</b> sol, <b>mavi</b> sağ hemisfer, <b>lila</b> beyincik (1–74), <b>krem</b> beyin sapı (81–125). Sağ ve sol aynı numaraları kullanır; parçalarını karıştırmayın.', 8.4)
y -= 48; yazi(c, 15, y, '5 · Bir parçayı katlamak', 11.5, ort=False, renk=ANA)
for i, (o, t) in enumerate(((0, 'kesilmiş, düz'), (.5, 'katlar yarım'), (1, 'katlar tam – kenarlar kavuşur'))):
    im, _, _ = goruntu(katla('hem', 'O', o), 250, 50, px=520); resim(im, 15+i*62, y-4, 56, 42); yazi(c, 43+i*62, y-50, t, 8, font='N')
par(15, y-54, 180, 'Kesmeden önce bütün kesik ve çizgi-nokta çizgilerin üzerinden cetvel + boş kalemle geçin. Önce <b>bütün</b> katları bükün, sonra yapıştırın. Bir dikiş yaklaşık 20–30 sn parmakla tutulur.', 8.8)
# ------------------------------------------------------------------ 3 parca haritasi
sayfa_bas('Parça haritası')
yazi(c, 15, 277, 'Sol hemisfer, patlatılmış görünüm', 11.5, ort=False, renk=ANA)
KAY = dict(F1=(-8, 45, 34), F2=(-32, 26, 2), F3=(-4, 60, -14), P1=(-26, -14, 34), P2=(-6, -46, 44), T=(-20, 2, -48), O=(-6, -70, -6))
els = [eleman('hem', a, KAY[a]) for a in HEM]
im, iz, gor = goruntu(els, 185, 12, px=1300); k = resim(im, 25, 272, 160, 112)
for e, a in zip(els, HEM):
    q = e['V'].reshape(-1, 3); u, v = iz(q.mean(0)); yazi(c, k[0]+u*k[2], k[1]+v*k[3], a, 12, hale=2.4)
im, iz, gor = goruntu([eleman('hem', 'M')], 0, 0, px=700); resim(im, 15, 155, 62, 48); yazi(c, 46, 102, 'M – medial (iç) yüz, kapak', 8.5, font='N')
im, iz, gor = goruntu(modul('bey', (0, -22, 0))+modul('sap'), 150, 20, px=700); resim(im, 82, 155, 55, 48); yazi(c, 110, 102, 'Beyincik (C, D, E) ve beyin sapı', 8.5, font='N')
im, iz, gor = goruntu(modul('hem', haric=('Y',)), 320, -38, px=700); k = resim(im, 142, 155, 55, 48); yazi(c, 170, 102, 'Y’nin kapattığı açıklık (altta)', 8.5, font='N')
q = iz(COK['hem'].P[[v for p in hepsi if p['mod'] == 'hem' and p['ad'] == 'Y' for f in p['yer'] for v in COK['hem'].fac[f]]].mean(0)); c.setStrokeColorRGB(.85, .1, .2); c.setLineWidth(1.4); c.circle((k[0]+q[0]*k[2])*mm, (k[1]+q[1]*k[3])*mm, 6*mm)
satir = [('Parça', 'Bölge', 'Sayfa (sol / sağ)', 'Yüz', 'Kendi içinde kapanan dikişler')]
BOL = dict(F1='Frontal lob', F2='Frontal lob', F3='Frontal lob (alt/orbital dâhil)', P1='Parietal lob', P2='Parietal lob', T='Temporal lob', O='Oksipital lob', M='Medial yüz (kapak)', Y='Beyin sapı yuvası, A',
    C1='Beyincik üst, sol', C2='Beyincik üst, sol', C3='Beyincik üst, sağ', C4='Beyincik üst, sağ', D1='Beyincik alt, sol', D2='Beyincik alt, sağ', E='Temas yüzeyi B', K='Mezensefalon', N='Pons', V='Medulla oblongata', U='Üst temas yüzeyi A', A='Alt kapak')
for mod in ('hem', 'bey', 'sap'):
    for p in hepsi:
        if p['mod'] != mod: continue
        s2 = [q['sayfa']+1 for q in hepsi if q['ad'] == p['ad'] and q['mod'] == 'hemR']
        satir.append((p['ad'], BOL[p['ad']], f"{p['sayfa']+1}"+(f' / {s2[0]}' if mod == 'hem' else ''), str(len(p['yer'])), metin_no(nolar(mod, [p['ad']])) or '—'))
y = 94
for i, r in enumerate(satir):
    if i % 2: c.setFillColorRGB(.96, .95, .97); c.rect(15*mm, (y-1.2)*mm, 180*mm, 3.9*mm, fill=1, stroke=0)
    for x, t in zip((17, 30, 84, 112, 124), r): yazi(c, x, y, t, 6.8, font='B' if i == 0 else 'N', ort=False)
    y -= 3.75
# ------------------------------------------------------------------ 4-5 hemisfer
sayfa_bas('Hemisfer (önce sol, sonra aynısı sağ) – 1')
adim(1, 12, 280, 90, 'Parçaların iç dikişlerini kapatın', [eleman('hem', 'T')], (180, -5), f"Her parçayı katlayın, önce kendi numaralarını yapıştırın. T: {N_('hem', ['T'])}. F1: {N_('hem', ['F1'])}. F2: {N_('hem', ['F2'])}. F3: {N_('hem', ['F3'])}. P1: {N_('hem', ['P1'])}. P2: {N_('hem', ['P2'])}. O: {N_('hem', ['O'])}.", num=('hem', nolar('hem', ['T'])))
adim(2, 108, 280, 90, 'F1 + F2', [eleman('hem', 'F1'), eleman('hem', 'F2', (-14, 0, -8), vurgu=True)], (175, 15), f"F2’yi (kırmızı kenarlı) F1’e birleştirin: {N_('hem', ['F1'], ['F2'])}. Uç köşeden başlayıp sırayla ilerleyin.", num=('hem', nolar('hem', ['F1'], ['F2'])))
adim(3, 12, 187, 90, '+ F3: frontal lob tamam', [eleman('hem', 'F1'), eleman('hem', 'F2'), eleman('hem', 'F3', (0, 26, -14), vurgu=True)], (150, 12), f"F3: F1 ile {N_('hem', ['F3'], ['F1'])}; F2 ile {N_('hem', ['F3'], ['F2'])}. Alındaki (ön) kısım ile orbital yüzü kapatır.", num=('hem', nolar('hem', ['F3'], ['F1', 'F2'])))
adim(4, 108, 187, 90, 'P1 + P2: parietal lob', [eleman('hem', 'P1'), eleman('hem', 'P2', (0, -16, 12), vurgu=True)], (195, 22), f"P1–P2: {N_('hem', ['P1'], ['P2'])}.", num=('hem', nolar('hem', ['P1'], ['P2'])))
adim(5, 12, 98, 90, 'Frontal + parietal: santral sulkus', H(['F1', 'F2', 'F3'])+H(['P1', 'P2'], kay=(0, -24, 4), vurgu=True), (180, 15), f"Santral sulkus dikişi: {N_('hem', ['P1', 'P2'], ['F1', 'F2', 'F3'])}. Dikiş santral sulkusu izler ve neredeyse düzdür (hafif dağ/düz); sulkusun oluğu baskıyla verilmiştir.", num=('hem', nolar('hem', ['P1', 'P2'], ['F1', 'F2', 'F3'])))
adim(6, 108, 98, 90, '+ O: oksipital lob', H(['F1', 'F2', 'F3', 'P1', 'P2'])+H(['O'], kay=(0, -26, -6), vurgu=True), (205, 12), f"Oksipital lobu parietale bağlayın: {N_('hem', ['O'], ['P1', 'P2'])}. Temporal lobla olan kenarları şimdilik açık bırakın.", num=('hem', nolar('hem', ['O'], ['P1', 'P2'])))
sayfa_bas('Hemisfer – 2')
AC = ['F1', 'F2', 'F3', 'P1', 'P2', 'O']
adim(7, 12, 280, 90, '+ T: temporal lob ve Sylvius yarığı', H(AC)+H(['T'], kay=(-6, 0, -28), vurgu=True), (180, 0), f"Önce frontal ile {N_('hem', ['T'], ['F1', 'F2', 'F3'])}; sonra parietal ile {N_('hem', ['T'], ['P1', 'P2'])}; en son oksipital ile {N_('hem', ['T'], ['O'])}.", num=('hem', nolar('hem', ['T'], AC)))
adim(8, 108, 280, 90, 'Kabuk hazır – içten görünüm', H(AC+['T']), (10, 12), "Medial kenar boydan boya açıktır. Kabuğu hafifçe esnetip bütün dikişleri içeriden kontrol edin, gerekirse kürdanla tutkal ekleyin.")
adim(9, 12, 187, 90, 'M kapağını kapatın', H(AC+['T'])+H(['M'], kay=(34, 0, 0), vurgu=True), (40, 14), f"M’nin kulakçıklarını geriye bükün. <b>Üst kenardan başlayın</b>: frontal {N_('hem', ['M'], ['F1', 'F2', 'F3'])}; sonra parietal {N_('hem', ['M'], ['P1', 'P2'])}, oksipital {N_('hem', ['M'], ['O'])}, en son temporal {N_('hem', ['M'], ['T'])}. Alttaki açıklıktan kürdan/parmakla içeriden bastırın.", num=('hem', nolar('hem', ['M'], AC)))
adim(10, 108, 187, 90, 'Y ile açıklığı kapatın', H(AC+['T', 'M'])+H(['Y'], kay=(8, 0, -26), vurgu=True), (320, -35), f"Bütün dikişler kuruyunca Y: {N_('hem', ['Y'], AC+['T', 'M'])}. Gri “A” yüzü dışarıda kalır; beyin sapı buraya oturacak.")
adim(11, 12, 92, 90, 'Biten sol hemisfer', modul('hem'), (170, 14), "Dış yüz: frontal (kırmızı), parietal (sarı), temporal (yeşil), oksipital (mavi).", hmax=58)
adim(12, 108, 92, 90, 'Sağ hemisfer', modul('hemR'), (10, 14), "Sayfa 3 ve 4 (mavi kulakçıklar) ile <b>1–10. adımları aynen</b> tekrarlayın. Numaralar aynıdır, biçim ayna görüntüsüdür.", hmax=58)
# ------------------------------------------------------------------ 6 beyincik
sayfa_bas('Beyincik (serebellum)')
Bq = lambda ads, **k: [eleman('bey', a, **k) for a in ads]
adim(13, 12, 280, 90, 'İç dikişler', Bq(['D1']), (200, -8), f"C1: {N_('bey', ['C1'])}. C2: {N_('bey', ['C2'])}. C3: {N_('bey', ['C3'])}. C4: {N_('bey', ['C4'])}. D1: {N_('bey', ['D1'])}. D2: {N_('bey', ['D2'])}.", num=('bey', nolar('bey', ['D1'])))
adim(14, 108, 280, 90, 'Üst yarı: C1 + C2, C3 + C4, sonra ikisi', Bq(['C1', 'C2'], kay=(-9, 0, 0))+Bq(['C3', 'C4'], kay=(9, 0, 0), vurgu=True), (250, 42), f"C1–C2: {N_('bey', ['C1'], ['C2'])}; C3–C4: {N_('bey', ['C3'], ['C4'])}; orta hat: {N_('bey', ['C1', 'C2'], ['C3', 'C4'])}. Açık lila bant vermistir; iki yarı orta hatta buluşur.", num=('bey', nolar('bey', ['C1', 'C2'], ['C3', 'C4'])))
adim(15, 12, 187, 90, 'Alt yarı: D1 + D2', Bq(['D1'], kay=(-9, 0, 0))+Bq(['D2'], kay=(9, 0, 0), vurgu=True), (262, -18), f"Orta hat boyunca: {N_('bey', ['D1'], ['D2'])}. Arkadaki derin çentik (posterior serebellar çentik) vadi katıdır.", num=('bey', nolar('bey', ['D1'], ['D2'])))
CC = ['C1', 'C2', 'C3', 'C4']
adim(16, 108, 187, 90, 'Üst + alt: yatay fissür', Bq(['D1', 'D2'])+Bq(CC, kay=(0, 0, 18), vurgu=True), (230, 8), f"Yatay fissür çevresi: {N_('bey', CC, ['D1', 'D2'])}. Arkadan başlayıp iki yandan öne ilerleyin.", num=('bey', nolar('bey', CC, ['D1', 'D2'])))
adim(17, 12, 92, 90, 'E ile kapatın', Bq(CC+['D1', 'D2'])+Bq(['E'], kay=(0, 20, 0), vurgu=True), (65, 12), f"E: {N_('bey', ['E'], CC+['D1', 'D2'])}. Gri “B” yüzü dışarıda; ponsa yapışacak.", hmax=58)
adim(18, 108, 92, 90, 'Biten beyincik', modul('bey'), (215, 18), "İnce çizgiler foliaları, koyu çizgiler primer ve yatay fissürleri gösterir.", hmax=58)
# ------------------------------------------------------------------ 7 sap
sayfa_bas('Beyin sapı')
Sq = lambda ads, **k: [eleman('sap', a, **k) for a in ads]
adim(19, 12, 280, 90, 'Üç halka: K, N, V', Sq(['K'], kay=(40, 0, -18))+Sq(['N'])+Sq(['V'], kay=(-34, 0, 26)), (90, 22), f"Her şeridi halka yapıp kapatın. K (mezensefalon): {N_('sap', ['K'])}; N (pons): {N_('sap', ['N'])}; V (medulla): {N_('sap', ['V'])}. Küçük kulakçıklar için cımbız kullanın.", num=('sap', nolar('sap', ['N'])))
adim(20, 108, 280, 90, 'K + N', Sq(['N'])+Sq(['K'], kay=(0, 0, 14), vurgu=True), (130, 14), f"Mezensefalonu ponsa yapıştırın: {N_('sap', ['K'], ['N'])}. K’daki dört açık oval (kollikuluslar) ponsun “B” yazan düz <b>arka</b> yüzüyle aynı taraftadır.", num=('sap', nolar('sap', ['K'], ['N'])))
adim(21, 12, 187, 90, 'N + V', Sq(['K', 'N'])+Sq(['V'], kay=(0, 0, -16), vurgu=True), (130, -6), f"Pontomedüller oluk: {N_('sap', ['N'], ['V'])}. Açık alt uçtan kürdanla bastırabilirsiniz.", num=('sap', nolar('sap', ['N'], ['V'])))
adim(22, 108, 187, 90, 'U ve A kapakları', Sq(['K', 'N', 'V'])+Sq(['U'], kay=(0, 0, 14), vurgu=True)+Sq(['A'], kay=(0, 0, -10), vurgu=True), (115, 25), f"U (üst, gri “A”): {N_('sap', ['U'], ['K', 'N', 'V'])}. A (alt): {N_('sap', ['A'], ['K', 'N', 'V'])}; istenirse açık bırakılabilir.")
adim(23, 12, 92, 90, 'Biten beyin sapı – önden', modul('sap'), (100, 6), "Pons üzerindeki enine çizgiler, medulladaki piramitler ve olivalar görünür.", hmax=58)
adim(24, 108, 92, 90, 'Biten beyin sapı – arkadan', modul('sap'), (285, 8), "Üstte dört kollikulus; ortadaki düz alan “B” temas yüzeyidir.", hmax=58)
# ------------------------------------------------------------------ 8 birlestirme
sayfa_bas('Son birleştirme')
adim(25, 12, 280, 90, 'Beyincik + beyin sapı (B–B)', modul('sap')+modul('bey', (0, -24, 0)), (150, 8), "Beyinciğin “B” yüzünü ponsun “B” yüzüne tutkallayın. Üst kenarları hizalı, orta hatlar üst üste. 5 dk bastırın.")
adim(26, 108, 280, 90, 'İki hemisfer (medial yüzler)', modul('hem', (-22, 0, 0))+modul('hemR', (22, 0, 0)), (90, 18), "İki düz medial yüz tam örtüşür. <b>Kalıcı:</b> ince PVA. <b>Açılabilir:</b> 3–4 parça çift taraflı bant/küçük mıknatıs; böylece korpus kallozum ve medial kıvrımlar görülebilir.")
adim(27, 12, 187, 90, 'Sap yuvaya (A–A)', modul('hem')+modul('hemR')+modul('bey', (0, 0, -30))+modul('sap', (0, 0, -30)), (205, 4), "Makedi ters çevirin. Beyin sapının “A” yüzünü iki yarım “A” yüzünün ortasına yapıştırın; kollikuluslar arkaya bakar. Beyincik oksipital lobların altına girer, arada yaklaşık 1 mm boşluk kalır. Hemisferler <b>açılabilir</b> kalsın istiyorsanız sapı yalnız sol yarım “A”ya yapıştırın.".replace('Makedi', 'Maketi'))
adim(28, 108, 187, 90, 'Alttan denetim', tum(), (90, -70), "Sap orta hatta; temporal loblar iki yanda; beyincik iki oksipital lobun altında simetrik olmalı.")
adim(29, 12, 92, 90, 'Sergi ayağı (S1 + S2, isteğe bağlı)', [kaide()], (125, 30), "S1 ve S2’yi katlayın, uçlarını birbirine yapıştırıp 12 kenarlı halka yapın. S2’nin iki çukuru arkaya (beyincik yarılarının altına), S1 öne (temporal lobların altına) gelir.", hmax=58)
adim(30, 108, 92, 90, 'Maket ayak üzerinde', tum()+[kaide()], (205, 8), "Halkanın iç boşluğundan beyin sapı geçer. Model yerine oturana kadar hafifçe çevirin.", hmax=58)
# ------------------------------------------------------------------ 9 atlas
sayfa_bas('Anatomi haritası')
BC = lambda ad: _pm.vertices[np.isin(_dk, [_adlar.index(k) for k in ad.split('+')])]*OL
def etiket(k, iz, gor, q, s, dx, dy, punto=7.2):
    u, v = iz(np.asarray(q, float)); x, y = k[0]+u*k[2], k[1]+v*k[3]; w = gen(s, punto, 'N')
    c.setStrokeColorRGB(.1, .1, .1); c.setLineWidth(.5); c.setFillColorRGB(0, 0, 0); c.circle(x*mm, y*mm, .55*mm, fill=1); X, Y = x+dx, y+dy
    if dx or dy: c.line(x*mm, y*mm, X*mm, Y*mm)
    xa = X if dx > 0 else X-w if dx < 0 else X-w/2
    yazi(c, xa+(1 if dx > 0 else -1 if dx < 0 else 0), Y-.8+(1.6 if dx == 0 and dy > 0 else -1.6 if dx == 0 else 0), s, punto, font='N', ort=False)
def mer(ad): v = BC(ad); return v[np.linalg.norm(v-v.mean(0), axis=1).argmin()]
yazi(c, 15, 277, 'Yan (lateral) görünüm – sol', 10.5, ort=False, renk=ANA)
im, iz, gor = goruntu(tum(), 180, 0, px=1200); k = resim(im, 52, 268, 108, 88)
OLn = np.array([1, 1, 1])*OL
_r = nolar('hem', ['T'], ['F1', 'F2', 'F3']); _q = [COK['hem'].P[list(e)].mean(0) for e in _r.values()]; SYL = _q[int(np.argmin([q[0] for q in _q]))]
for s, q, dx, dy in (('Frontal lob', (-50, 35, 15), -30, 4), ('Presantral girus', mer('precentral'), -62, 26), ('Santral sulkus', np.array((-45, -16, 56))*OLn, -40, 17), ('Postsantral girus', mer('postcentral'), 62, 25), ('Parietal lob', np.array((-40, -60, 45))*OLn, 38, 4),
    ('Oksipital lob', np.array((-30, -92, 2))*OLn, 22, 4), ('Beyincik', (-40, -70, -42), 30, -2), ('Temporal lob', np.array((-62, -20, -10))*OLn, -62, -30), ('Sylvius (lateral) yarığı', SYL, -48, -8), ('Beyin sapı', np.array((-8, -47, -65))*OLn, -22, -4)):
    etiket(k, iz, gor, q, s, dx, dy)
yazi(c, 15, 168, 'Medial görünüm (sağ hemisfer kaldırılmış)', 10.5, ort=False, renk=ANA)
im, iz, gor = goruntu(modul('hem')+modul('bey')+modul('sap'), 0, 0, px=1200); k = resim(im, 52, 162, 108, 88)
for s, q, dx, dy in (('Singulat girus', (0, -5, 36), 44, 34), ('Korpus kallozum', (0, 33, 6), 40, -9), ('Lateral ventrikül', (0, 14, 17), 51, 12), ('Talamus', (0, -14, 7), 68, -21), ('Prekuneus', (0, -55, 42), -36, 22), ('Kuneus', (0, -80, 18), -24, 10), ('Parieto-oksipital sulkus', (0, -68, 25), -30, 18),
    ('Beyincik', (40, -70, -35), -26, -4), ('Pons', (12, -25, -30), 58, -13), ('Medulla oblongata', (6, -47, -58), 60, -8), ('Mezensefalon', (13, -25, -14), 62, -15.5), ('Frontal lob', (0, 50, 25), 28, 16)):
    etiket(k, iz, gor, np.array(q, float)*OL, s, dx, dy)
y = par(15, 66, 180, '<b>Renkler.</b> Frontal kırmızı · parietal sarı · temporal yeşil · oksipital mavi · beyincik lila · beyin sapı turuncu tonları (mezensefalon, pons, medulla). Medial yüzde singulat girusun ön yarısı frontal, arka yarısı parietal renktedir (FreeSurfer lob eşlemesi).', 8.4)
y = par(15, y-2.5, 180, '<b>Sadeleştirmeler.</b> Dış biçim düz yüzlere indirgenmiş, Sylvius yarığı ve beyincik çentiği gerçek oluk olarak katlanmış, diğer sulkus ve giruslar baskıyla verilmiştir. Sağ hemisfer solun ayna görüntüsüdür (gerçekte hafif asimetri vardır). Beyincik foliaları MR’de çözülemediğinden yelpaze düzeninde çizilmiştir; beyin sapının yüzey ayrıntıları da çizimdir. İnsula Sylvius yarığının içinde kaldığı için görünmez. Kraniyal sinirler ve damarlar yoktur.', 8.4)
y = par(15, y-2.5, 180, '<b>Sorun giderme.</b> Kenar kavuşmuyorsa: ölçek çubuğunu ölçün, dağ/vadi yönünü denetleyin, katları tam açılana kadar bükün. Sıra atlanmışsa kulakçığı ıslatmadan, spatula ile açıp yeniden yapıştırın. Beyaz kesim kenarlarını kuru boya ile kapatabilirsiniz.', 8.4)
par(15, y-2.5, 180, 'Veri: FreeSurfer fsaverage (Fischl ve ark. 1999; Desikan ve ark. 2006), MNE-Python dağıtımı. Eğitim amaçlıdır, tıbbi kullanım için değildir.', 7, renk=GRI)
c.save(); print(CIK, sn[0])
