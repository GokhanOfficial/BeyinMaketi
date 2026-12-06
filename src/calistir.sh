#!/bin/bash
# Hepsini sifirdan uretir (veri/mne/fsaverage gerekir; bkz. README)
set -e; cd "$(dirname "$0")/.."; mkdir -p cikti /tmp/beyin_onizleme
r() { s=$1; shift; .venv/bin/python -I -c "import sys; sys.path.insert(0,'src'); sys.argv=sys.argv[1:]; exec(compile(open('src/'+sys.argv[0]).read(), sys.argv[0], 'exec'))" "$s" "$@"; }
O=/tmp/beyin_onizleme
r adim1_hacim.py $O/1.png; r adim2_hemisfer.py $O/2.png; r adim3_hemisfer_son.py $O/3.png; r adim4_sap_beyincik.py $O/4.png 17; r adim5_birlestir.py $O/5.png
r adim6_acinim.py x 60; r adim7_yerlesim.py $O/7.png; r adim8_raster.py 400; r adim9_pdf.py; r adim10_kilavuz.py; r denetim.py
