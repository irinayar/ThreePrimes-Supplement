"""Claude: unions of dead zones of orders 0..M (in the variable k, shifts t_2 = 1, t_3 = t_5 = 0), r = 1/5, levels j <= J of
the bases 2, 3, 5 (levels up to the smallest top level).  Every union is an interval free of witnesses, so end/start of a
union is a lower bound for any constant K (window starting just below the union).  Exact rationals.
Usage: python zones_orders.py J M"""
import sys, math
from fractions import Fraction

J, M = int(sys.argv[1]), int(sys.argv[2])
r = Fraction(1, 5)
top = min(p ** (J * J) for p in (2, 3, 5))
Z = []
for p, t in ((2, 1), (3, 0), (5, 0)):
    for j in range(1, J + 1):
        q = p ** (j * j)
        if q > top:
            break
        for m in range(M + 1):
            Z.append(((m + r) * q + t, (m + 1 - r) * q + t, p, j, m))
Z.sort()
U = []
for lo, hi, p, j, m in Z:
    if U and lo <= U[-1][1]:
        if hi > U[-1][1]:
            U[-1][1] = hi
        U[-1][2].append((p, j, m))
    else:
        U.append([lo, hi, [(p, j, m)]])


def lg(x):
    return math.log10(x.numerator) - math.log10(x.denominator)


# keep unions that start below the top level's order-0 end, so that all relevant zones are present (levels above top omitted)
U = [u for u in U if u[1] < r * top]
U5 = [u for u in U if lg(u[0]) > 5]
best = sorted(U5, key=lambda u: lg(u[1]) - lg(u[0]), reverse=True)[:6]
print("J=%d M=%d: unions %d; largest end/start:" % (J, M, len(U)))
for u in best:
    print("   %.4f  start about 1e%.2f  zones %s" % (10 ** (lg(u[1]) - lg(u[0])), lg(u[0]), u[2][:8]))
