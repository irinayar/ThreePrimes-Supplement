"""Claude, Tuesday 2026-12-08 (Phoenix): which centre digits d are bad for EVERY (x, y) in the box?
Point test (x, y fixed numbers, no ranges): the convergent value C/(d+x+y) and the Ostrowski values
C (m + l x)|m - l(d+y)|/(d+y+x), 1 <= l <= LMAX, 0 <= m <= l(d+1), gcd(m,l)=1, are tested against the good set.
For each d we sample (x, y) on a grid of [0,1]^2 and report the share of good points.  Floating point.
Usage: python intrinsic_bad.py LMAX mo r p pp GRID"""
import sys, math
sys.argv_saved = list(sys.argv)
from cf_window_stages import good_merged

LMAX, mo, r, p, pp, G = (int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
                         int(sys.argv[6]))
C = 2 * math.sqrt(math.log(p) * math.log(pp))
Lt, Ut = math.log((mo + r) / (1 - r)), math.log((1 - r) / r)
merged = good_merged(Lt, Ut)
T = merged[0][1] if merged[0][0] == 0.0 else 0.0
D0 = math.floor(C / T) + 1
print('good set (first pieces):', [(round(a, 5), round(b, 5)) for a, b in merged[:8]], 'D0 =', D0)


def good_point(z):
    return any(a < z < b for a, b in merged)


def point_good(d, x, y):
    if good_point(C / (d + x + y)):
        return True
    for l in range(1, LMAX + 1):
        for m in range(0, l * (d + 1) + 1):
            if math.gcd(m, l) != 1 and not (m == 0 and l == 1):
                continue
            v = (m + l * x) * abs(m - l * (d + y)) / (d + y + x)
            if v > 0 and good_point(C * v):
                return True
    return False


always_bad = []
for d in range(1, D0 + 1):
    pts = [((i + 0.5) / G, (j + 0.5) / G) for i in range(G) for j in range(G)]
    share = sum(point_good(d, x, y) for x, y in pts) / len(pts)
    print('d=%2d share of good (x,y): %.4f' % (d, share))
    if share == 0:
        always_bad.append(d)
print('digits bad at every grid point:', always_bad)
