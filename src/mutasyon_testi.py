import pickle,sys,subprocess,shutil
import numpy as np
from veri_yukle import SAG
from acinim import *
t=open('src/denetim.py').read().replace("open(KOK/'cikti/denetim_raporu.txt', 'w').write","(lambda *_: 0)")
yed=SAG/'yerlesim.pkl'
for ad in ('kose','aci','cakisma'):
    COK,H,NS=pickle.loads(yed.read_bytes())
    if ad=='kose':
        p=[q for q in H if q['ad']=='F1' and q['mod']=='hem'][0]; f=list(p['yer'])[3]; k=list(p['yer'][f])[0]; p['yer'][f][k]=p['yer'][f][k]+[1.,0]
    if ad=='aci':
        o=Cok.dih; Cok.dih=lambda s,e,o=o: -o(s,e) if e==sorted([q for q in H if q['ad']=='T'][0]['kat'])[7] else o(s,e)
    if ad=='cakisma':
        p=[q for q in H if q['ad']=='F1' and q['mod']=='hem'][0]; p['yer']={f:{k:x+[12,-12] for k,x in y.items()} for f,y in p['yer'].items()}
    m=SAG/f'mut_{ad}.pkl'; m.write_bytes(pickle.dumps((COK,H,NS)))
    kod=t.replace("SAG/'yerlesim.pkl'",f"SAG/'mut_{ad}.pkl'")
    try:
        import io,contextlib; b=io.StringIO()
        with contextlib.redirect_stdout(b): exec(compile(kod,'d','exec'),{'__name__':'m'})
        r=[l for l in b.getvalue().splitlines() if l.startswith('KALDI')]
    except Exception as e: r=['istisna '+repr(e)[:80]]
    if ad=='aci': Cok.dih=o
    print(ad,'->',r or 'YAKALANMADI'); m.unlink()
