"""fsaverage verisi: pial yuzey, lob etiketleri, aseg hacmi (tkr RAS, mm)."""
import numpy as np, nibabel as nib, trimesh
from pathlib import Path
KOK = Path(__file__).resolve().parent.parent
S = KOK/'veri/mne/fsaverage'
SAG = KOK/'veri'
LOB = dict(F=0, P=1, T=2, O=3)
LOBADI = {0: 'Frontal lob', 1: 'Parietal lob', 2: 'Temporal lob', 3: 'Oksipital lob'}
# FreeSurfer lob eslemesi (Desikan-Killiany); singulat on/arka -> frontal/parietal
_F = 'caudalanteriorcingulate caudalmiddlefrontal lateralorbitofrontal medialorbitofrontal paracentral parsopercularis parsorbitalis parstriangularis precentral rostralanteriorcingulate rostralmiddlefrontal superiorfrontal frontalpole'
_P = 'inferiorparietal isthmuscingulate postcentral posteriorcingulate precuneus superiorparietal supramarginal'
_T = 'bankssts entorhinal fusiform inferiortemporal middletemporal parahippocampal superiortemporal temporalpole transversetemporal'
_O = 'cuneus lateraloccipital lingual pericalcarine'
DK = {}
for k, s in zip(range(4), (_F, _P, _T, _O)):
    for n in s.split(): DK[n] = k
DK['insula'] = 4

def pial():
    v, f = nib.freesurfer.read_geometry(str(S/'surf/lh.pial'))
    lab, ct, names = nib.freesurfer.read_annot(str(S/'label/lh.aparc.annot'))
    adlar = [n.decode() for n in names]
    L = np.array([DK.get(n, 5) for n in adlar])
    lob = np.where(lab < 0, 5, L[lab])
    sulc = nib.freesurfer.read_morph_data(str(S/'surf/lh.sulc'))
    curv = nib.freesurfer.read_morph_data(str(S/'surf/lh.curv'))
    return trimesh.Trimesh(v, f, process=False), lob, lab, adlar, sulc, curv

def aseg():
    """Etiket hacmi; eksenler dogrudan (x,y,z) RAS olacak sekilde. d[i,j,k] -> (i+x0, ...)"""
    a = nib.load(str(S/'mri/aparc+aseg.mgz')); d = np.asarray(a.dataobj).astype(int)
    # x = 128-i ; y = k-128 ; z = 128-j
    d = d[::-1].transpose(0, 2, 1)[:, :, ::-1]
    o = np.array([128-255, -128, 128-255])
    return d, o
