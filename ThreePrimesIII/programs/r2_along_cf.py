"""Claude, Tuesday 2026-12-08 (Phoenix): the two-level window with zones of all orders (R2), certified from below,
along the continued fraction of sqrt(log pp/log p), compared with the order-0 full window R.

For a candidate (k, b, a, g in [g_lo, g_hi]) and an integer j with 1 < u = exp(j^2 g), u in [u_lo, u_hi]:
a point x (in units of the smaller level Q) is live for both levels if |x - n| < r and |x - n' u| < r u for integers
n, n' >= 0.  Above x = r the first common live point is >= X_lo, where X_lo is the minimum over pairs (n, n'),
n, n' >= 1, for which an overlap is possible for some u in [u_lo, u_hi] (|n - n' u| < r (1 + u) tested with
interval bounds), of max(n - r, n' u_lo (1 - r)) - 1e-30; pairs with n' = 0 cannot overlap when r u_hi < 1 - r.
For u_hi >= (1 - r)/r the window is the order-0 zone of Q: ratio (1 - r)/r.  R2_lo = X_lo / r.
Usage: python -I r2_along_cf.py DIGITS p pp"""
import sys, math
from fractions import Fraction as F
from decimal import Decimal, getcontext
PL, PP = int(sys.argv[2]), int(sys.argv[3])
sys.argv = [sys.argv[0], sys.argv[1]]
exec(open('fd_core_pair.py', encoding='utf-8').read())


def expD(y):
    getcontext().prec = 50
    return Decimal(y.numerator) / Decimal(y.denominator)


def R2_lo(ulo, uhi, r):
    """certified lower bound for the all-orders two-level window ratio; floats with a safety margin 1e-9."""
    ulo, uhi = float(ulo), float(uhi)
    if r * uhi >= 1 - r:
        return None
    best = math.inf
    n2 = 0
    while True:
        n2 += 1
        start = n2 * ulo * (1 - r)
        if start - 1e-9 > best:
            break
        clo, chi = n2 * ulo, n2 * uhi
        for n in range(max(1, math.floor(clo - r - r * uhi) - 1), math.ceil(chi + r + r * uhi) + 2):
            dist = 0.0 if clo <= n <= chi else min(abs(n - clo), abs(n - chi))
            if dist < r * (1 + uhi) + 1e-9:
                best = min(best, max(n - r, start) - 1e-9)
        if n2 > 10 ** 6:
            break
    return best / r


radii = [F(1, 5), F(3, 20), F(1, 10), F(1, 20), F(1, 50), F(1, 100)]
for r in radii:
    rf = float(r)
    best2 = (0, None, None)
    for (k, b, a, glo, ghi) in cands:
        j = 1
        while True:
            ul = math.exp(float(j * j * glo)) * (1 - 1e-12)
            uh = math.exp(float(j * j * ghi)) * (1 + 1e-12)
            if rf * uh >= 1 - rf:
                break
            if ul > 1:
                R = R2_lo(ul, uh, rf)
                if R is not None and R > best2[0]:
                    best2 = (R, k, len(str(b)), ul)
            j += 1
    print('pair {%d,%d} r=%s: best all-orders two-level ratio %.6f at k=%s (digits %s), u=%.9f; sup S(r) of the order-0 window: see Table 9' % (
        PL, PP, r, best2[0], best2[1], best2[2], best2[3] if best2[3] else 0))
