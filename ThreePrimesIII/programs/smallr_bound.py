"""Claude, 7 December 2026: the bound of the small-radius corollary of ThreePrimesIII (Section 3.15),
K >= rho exp((sqrt(H) - sqrt(U))^2) with rho = (1-r)/r, H = log(rho/2), U = 1.32 (double precision), extracted from the
article-editing script edit_smallr.py (not published: it edits local files)."""
import math

U = 1.32


def bound(r):
    rho = (1 - r) / r
    H = math.log(rho / 2)
    assert H >= U
    return rho * math.exp((math.sqrt(H) - math.sqrt(U)) ** 2)


rmax = 1 / (1 + 2 * math.exp(U))          # H >= U  <=>  rho >= 2 e^U
vals = {r: bound(r) for r in (0.1, 0.01, 0.001, 0.0001)}
for r, v in vals.items():
    print("r = %g: bound %.2f, (2-r)/r = %.1f" % (r, v, (2 - r) / r))
print("largest radius with H >= U: %.4f" % rmax)
assert rmax > 0.1178 and vals[0.001] > 6000 and vals[0.0001] > 1.5e5
