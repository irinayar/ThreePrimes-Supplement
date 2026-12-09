"""Claude: live intervals (complements of the dead zones, in the variable k, with the shift t_2 = 1) up to X, r = 1/5,
and the witnesses in each (from witnesses_list.txt).  For each live interval [L, R] (integers): number of witnesses,
first witness / L, R / last witness.  Exact rational arithmetic.  Usage: python live_witness.py witnesses_list.txt 1e11"""
import sys, bisect
from fractions import Fraction

w = [int(x) for x in open(sys.argv[1]).read().split()]
X = int(float(sys.argv[2]))
r = Fraction(1, 5)
zones = []
for p, t in ((2, 1), (3, 0), (5, 0)):
    j = 1
    while True:
        q = p ** (j * j)
        lo, hi = r * q + t, (1 - r) * q + t      # k - t in [rq, (1-r)q] is dead
        if lo > 2 * X:
            break
        zones.append((lo, hi))
        j += 1
zones.sort()
U = []
for lo, hi in zones:
    if U and lo <= U[-1][1]:
        U[-1][1] = max(U[-1][1], hi)
    else:
        U.append([lo, hi])
# live integer intervals between unions
live = []
prev_hi = Fraction(0)
for lo, hi in U:
    L = int(prev_hi) + 1              # first integer > prev_hi
    R = -(-lo // 1) - 1 if lo.denominator == 1 else int(lo)   # last integer < lo
    if L <= R:
        live.append((L, R))
    prev_hi = hi
print("unions", len(U), "live intervals", len(live))
# every witness must lie in a live interval
for k in w:
    i = bisect.bisect_right(live, (k, float('inf'))) - 1
    assert i >= 0 and live[i][0] <= k <= live[i][1], ("witness in a dead zone", k)
print("all %d witnesses lie in live intervals" % len(w))
for L, R in live:
    if L > w[-1] * 2 and R > X:
        print("  [%d, %d]  beyond the computed range" % (L, R))
        break
    a, b = bisect.bisect_left(w, L), bisect.bisect_right(w, min(R, X))
    n = b - a
    tail = "" if R <= X else " (computed only to %.0e)" % X
    if n:
        print("  [%d, %d] ratio %.3f: %d witnesses, first/L %.3f, R/last %.3f%s" % (L, R, R / L, n, w[a] / L, min(R, X) / w[b - 1], tail))
    else:
        print("  [%d, %d] ratio %.3f: NO witness%s" % (L, R, R / L, tail))
