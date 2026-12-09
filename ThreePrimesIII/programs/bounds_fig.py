"""Claude, Tuesday 2026-12-08 (Phoenix): data of the log-log figure of the best certified eventual bounds
(ThreePrimesIII 3.15, fig:boundsall) and a least-squares slope.  Floating point, values cut down to 3 decimals."""
import math
from fractions import Fraction as F

rows = [  # r, K bound (exact), label
    (F(1, 5), F(9), '9'), (F(3, 20), F(19), '19'), (F(7, 50), F(143, 7), '143/7'), (F(13, 100), F(287, 13), '287/13'),
    (F(3, 25), F(24), '24'), (F(1, 10), F(29), '29'), (F(9, 100), F(391, 9), '391/9'), (F(2, 25), F(49), '49'),
    (F(7, 100), F(493, 7), '493/7'), (F(1, 20), F(119), '119'), (F(1, 25), F(149), '149'), (F(1, 50), F(649), '649'),
    (F(1, 100), F(2899), '2899'), (F(1, 200), F(6999), '6999')]


def cut(z, d=3):
    return math.floor(z * 10 ** d) / 10 ** d


xs, ys = [], []
for r, K, lab in rows:
    x, y = math.log10(1 / float(r)), math.log10(float(K))
    xs.append(x); ys.append(y)
    print('r=%s K>=%s  log10(1/r)=%.3f  log10 K=%.3f  K*r^2=%.4f' % (r, lab, cut(x), cut(y), cut(float(K * r * r), 4)))
n = len(xs)
mx, my = sum(xs) / n, sum(ys) / n
slope = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)
print('least-squares slope of log10 K against log10(1/r) over %d radii: %.3f' % (n, slope))
xs2 = [x for x, (r, K, l) in zip(xs, rows) if r <= F(1, 20)]
ys2 = [y for y, (r, K, l) in zip(ys, rows) if r <= F(1, 20)]
m2x, m2y = sum(xs2) / len(xs2), sum(ys2) / len(ys2)
s2 = sum((a - m2x) * (b - m2y) for a, b in zip(xs2, ys2)) / sum((a - m2x) ** 2 for a in xs2)
print('slope over r <= 1/20 (%d radii): %.3f' % (len(xs2), s2))
# TikZ coordinates: x = 2 + 6*(log10(1/r) - 0.6) cm ... printed as a coordinate list
print('coords ' + ' '.join('(%.3f,%.3f)' % (a, b) for a, b in zip(xs, ys)))
