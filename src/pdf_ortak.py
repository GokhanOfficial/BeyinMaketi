from reportlab.pdfgen import canvas
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import numpy as np
for a, f in (('N', 'NotoSans-Regular'), ('B', 'NotoSans-Bold'), ('I', 'NotoSans-Italic')):
    pdfmetrics.registerFont(TTFont(a, f'/usr/share/fonts/noto/{f}.ttf'))
KESIM = dict(renk=(0, 0, 0), kal=.65, des=None)
DAG = dict(renk=(.05, .05, .05), kal=.55, des=(3.2, 1.8))
VADI = dict(renk=(.80, 0, .10), kal=.75, des=(5, 1.6, .9, 1.6))
KULAK_R = (.93, .95, .90)
KULAK = dict(hem=(.91, .95, .87), hemR=(.87, .92, .98), bey=(.95, .90, .97), sap=(.98, .93, .86), kaide=(.93, .93, .93))
def cizgi(c, a, b, st, hale=True):
    c.setLineCap(0)
    if hale and st is not KESIM:
        c.setDash(); c.setStrokeColorRGB(1, 1, 1, .75); c.setLineWidth(st['kal']+.5); c.line(a[0]*mm, a[1]*mm, b[0]*mm, b[1]*mm)
    c.setStrokeColorRGB(*st['renk'], 1); c.setLineWidth(st['kal'])
    c.setDash(*([list(st['des']), 0] if st['des'] else [])); c.line(a[0]*mm, a[1]*mm, b[0]*mm, b[1]*mm); c.setDash()
def yol(c, pts, dolgu=None, st=None):
    p = c.beginPath(); p.moveTo(pts[0][0]*mm, pts[0][1]*mm)
    for q in pts[1:]: p.lineTo(q[0]*mm, q[1]*mm)
    p.close()
    if dolgu: c.setFillColorRGB(*dolgu, 1)
    if st: c.setStrokeColorRGB(*st['renk'], 1); c.setLineWidth(st['kal']); c.setDash(*([list(st['des']), 0] if st['des'] else []))
    c.drawPath(p, fill=1 if dolgu else 0, stroke=1 if st else 0); c.setDash()
def yazi(c, x, y, s, punto, aci=0, font='B', renk=(0, 0, 0), hale=.0, ort=True):
    c.saveState(); c.translate(x*mm, y*mm); c.rotate(aci)
    w = pdfmetrics.stringWidth(s, font, punto); x0 = -w/2 if ort else 0; y0 = -punto*.35 if ort else 0
    if hale:
        c.saveState(); t = c.beginText(x0, y0); t.setFont(font, punto); t.setTextRenderMode(1); c.setStrokeColorRGB(1, 1, 1, .85); c.setLineWidth(hale); c.setLineJoin(1); t.textOut(s); c.drawText(t); c.restoreState()
    t = c.beginText(x0, y0); t.setFont(font, punto); t.setTextRenderMode(0); c.setFillColorRGB(*renk, 1); t.textOut(s); c.drawText(t)
    c.restoreState()
def gen(s, punto, font='B'): return pdfmetrics.stringWidth(s, font, punto)/mm
