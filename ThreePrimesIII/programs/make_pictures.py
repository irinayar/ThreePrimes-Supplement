"""Claude, Tuesday 2026-12-08 (Phoenix): picture-environment sources of fig:boundsall and fig:badgap for ThreePrimesIII.
Writes pic_bounds.tex and pic_gap.tex.  Drawing coordinates only (floating, rounded to 0.1 mm)."""
import math

pts = [(0.699, 0.954), (0.824, 1.279), (0.854, 1.310), (0.886, 1.344), (0.921, 1.380), (1.000, 1.462),
       (1.046, 1.638), (1.097, 1.690), (1.155, 1.848), (1.301, 2.076), (1.398, 2.173), (1.699, 2.812),
       (2.000, 3.462), (2.301, 3.845)]
X = lambda x: 12 + 60 * (x - 0.6)
Y = lambda y: 6 + 16 * (y - 0.8)
out = [r'\setlength{\unitlength}{1mm}', r'\begin{picture}(130,68)']
out.append(r'\put(12,6){\vector(1,0){112}}\put(12,6){\vector(0,1){58}}')
out.append(r'\put(126,6){\makebox(0,0)[l]{\small $\log_{10}(1/r)$}}\put(12,66){\makebox(0,0){\small $\log_{10}K$}}')
for t in (0.7, 1.0, 1.5, 2.0, 2.3):
    out.append(r'\put(%.1f,6){\line(0,-1){1.5}}\put(%.1f,1.5){\makebox(0,0){\scriptsize $%s$}}' % (X(t), X(t), t))
for t in (1, 2, 3, 4):
    out.append(r'\put(12,%.1f){\line(-1,0){1.5}}\put(7,%.1f){\makebox(0,0){\scriptsize $%d$}}' % (Y(t), Y(t), t))
for x, y in pts:
    out.append(r'\put(%.1f,%.1f){\circle*{1.4}}' % (X(x), Y(y)))
# reference line of slope 2 through the point r = 1/100
x0, x1 = 0.7, 2.3
y0, y1 = 3.462 + 2 * (x0 - 2), 3.462 + 2 * (x1 - 2)
out.append(r'\qbezier[60](%.1f,%.1f)(%.1f,%.1f)(%.1f,%.1f)' % (X(x0), Y(y0), (X(x0) + X(x1)) / 2, (Y(y0) + Y(y1)) / 2, X(x1), Y(y1)))
out.append(r'\put(%.1f,%.1f){\makebox(0,0)[l]{\scriptsize slope $2$}}' % (X(2.05), Y(4.1)))
out.append(r'\end{picture}')
open('pic_bounds.tex', 'w', encoding='utf-8', newline='\n').write('\n'.join(out) + '\n')

V = lambda v: 4 + (v - 0.08) * 3000          # [0.08, 0.12] -> [4, 124] mm
g = [r'\setlength{\unitlength}{1mm}', r'\begin{picture}(130,40)']
g.append(r'\put(4,14){\line(1,0){120}}')
g.append(r'\linethickness{2mm}\put(4,14){\line(1,0){%.1f}}\put(%.1f,14){\line(1,0){%.1f}}\linethickness{0.4pt}' % (
    V(0.08664) - 4, V(0.1124), 124 - V(0.1124)))
for v, lab in ((0.08, '0.08'), (0.08664, '0.08664'), (0.1124, '0.11240'), (0.12, '0.12')):
    g.append(r'\put(%.1f,14){\line(0,-1){3}}\put(%.1f,8){\makebox(0,0){\scriptsize $%s$}}' % (V(v), V(v), lab))
for d, v in ((19, 0.09132), (18, 0.09635), (17, 0.10198), (16, 0.10831)):
    g.append(r'\put(%.1f,14){\circle*{1.8}}\put(%.1f,18.5){\makebox(0,0){\scriptsize $d=%d$}}' % (V(v), V(v), d))
g.append(r'\linethickness{0.8mm}\put(%.1f,26){\line(1,0){%.1f}}\linethickness{0.4pt}' % (V(0.08699), V(0.10872) - V(0.08699)))
g.append(r'\put(%.1f,30.5){\makebox(0,0){\scriptsize $l=1$, $m^\prime\in\{0,d\}$, all $d\in D$}}' % ((V(0.08699) + V(0.10872)) / 2))
g.append(r'\put(%.1f,3){\makebox(0,0){\scriptsize gap $(U/16,\,L/9)$ of the good set}}' % ((V(0.08664) + V(0.1124)) / 2))
g.append(r'\put(12,20){\makebox(0,0){\scriptsize $j=4$}}\put(110,20){\makebox(0,0){\scriptsize $j=3$}}')
g.append(r'\end{picture}')
open('pic_gap.tex', 'w', encoding='utf-8', newline='\n').write('\n'.join(g) + '\n')
print('ok')
