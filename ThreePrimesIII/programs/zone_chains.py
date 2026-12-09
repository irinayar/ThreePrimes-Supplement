"""Claude: chains of overlapping dead zones [r q, (1-r) q] for q = p^(j^2), p in {2,3,5}, j >= 1 (exact rationals).
For each maximal union of overlapping zones: number of levels in it, ratio end/start; and the ratio of the live gap
between consecutive unions (the shift t_p is ignored: it moves the zones by 1).  Usage: python zone_chains.py a b jmax
(r = a/b)."""
import sys
from fractions import Fraction

a, b, J = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
r = Fraction(a, b)
Q = sorted((p ** (j * j), p, j) for p in (2, 3, 5) for j in range(1, J + 1))
# only levels whose zone is below the zones of the last level of every base are complete: cut at the least top level
top = min(5 ** (J * J), 3 ** (J * J), 2 ** (J * J))
Q = [t for t in Q if t[0] <= top]
unions = []
cur = None
for q, p, j in Q:
    lo, hi = r * q, (1 - r) * q
    if cur is not None and lo <= cur[1]:
        cur[1] = max(cur[1], hi)
        cur[2].append((p, j))
    else:
        if cur is not None:
            unions.append(cur)
        cur = [lo, hi, [(p, j)]]
unions.append(cur)
import math


def lg(x):
    return math.log10(x.numerator) - math.log10(x.denominator) if x.numerator > 2 ** 1000 else math.log10(float(x))


print("r = %s; levels %d; maximal unions %d" % (r, len(Q), len(unions)))
from collections import Counter
cnt = Counter(len(u[2]) for u in unions)
print("number of levels in a union -> how many unions:", dict(sorted(cnt.items())))
for m in sorted(cnt):
    big = [u for u in unions if len(u[2]) == m]
    best = max(big, key=lambda u: lg(u[1]) - lg(u[0]))
    print("  %d levels: largest ratio end/start = %.4f, e.g. %s, start about 1e%.1f" % (
        m, 10 ** (lg(best[1]) - lg(best[0])), best[2], lg(best[0])))
last4 = [u for u in unions if len(u[2]) >= 4]
print("unions with >= 4 levels:", [(u[2], "start 1e%.1f" % lg(u[0])) for u in last4])
# live gaps: ratio next.start / this.end  (>1 when the live zone is nonempty)
gaps = [(lg(v[0]) - lg(u[1]), u[2], v[2]) for u, v in zip(unions, unions[1:])]
print("live gap ratios (next start / previous end): smallest 5 (log10):")
for g in sorted(gaps, key=lambda t: t[0])[:5]:
    print("   ratio %.6f  after %s before %s" % (10 ** g[0], g[1], g[2]))
print("live gaps beyond start 1e100: smallest ratio %.6f" % min(10 ** g[0] for g, u in zip(gaps, unions[1:]) if lg(u[0]) > 100))
