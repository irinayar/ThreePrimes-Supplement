"""Claude, Tuesday 2026-12-08 (Phoenix): exact certificate that a digit block D is BAD EVERYWHERE for the
candidate method at radius r, dead-zone order mo, base pair {p, pp}.

Setting (as in cf_elim_graph.py / cf_graph_exact.py, ThreePrimesIII 3.15): beta has partial quotients a_j,
x = q_(k-1)/q_k = [0; a_k, ..., a_1], y = [0; a_(k+2), a_(k+3), ...], d = a_(k+1).  The method calls position k good
if C/(d+x+y) (convergent) or C*(m + l x)|m - l(d+y)|/(d+x+y) (candidate b = m q_k + l q_(k-1), 1 <= l <= LMAX,
0 <= m <= l(d+1), gcd(m, l) = 1) lies in the good set G = union_k [Lt/k^2, Ut/k^2],
Lt = log((mo+r)/(1-r)), Ut = log((1-r)/r), C = 2 sqrt(log p log pp).

Claim checked here: if a_k, a_(k+1), a_(k+2) all lie in D, then x, y lie in [1/(max D + 1), 1/min D] and
EVERY one of these values lies outside an OUTWARD enclosure of G (so outside G itself).  Interval arithmetic in
exact fractions: logarithms enclosed with radius 1e-50 (60-digit Decimal), C enclosed outward, V enclosed by
num_lo*|s|_lo/den_hi <= V <= num_hi*|s|_hi/den_lo with s = m - l(d+y) of constant sign on the box.
A candidate whose s-range contains 0 would stop the certificate (reported as FAIL).
Usage: python bad_shift_exact.py LMAX mo r_num r_den p pp d1,d2,...   prints PASS/FAIL and the smallest distance."""
import sys, math
from fractions import Fraction as F
from decimal import Decimal, getcontext

getcontext().prec = 60
RAD = F(1, 10 ** 50)
GRID = 10 ** 30


def ln_iv(x):          # copied from cf_elim_exact.py (earlier programs of the same series)
    d = (Decimal(x.numerator) / Decimal(x.denominator)).ln()
    v = F(d)
    return v - RAD, v + RAD


def sqrt_iv(lo, hi):   # copied from cf_elim_exact.py
    def isqrt_frac(z, up):
        n = int(z * GRID * GRID)
        s = math.isqrt(n)
        if up:
            s += 1
        return F(s, GRID)
    return isqrt_frac(lo, False), isqrt_frac(hi, True)


def cutdown(z, digits=12):
    n = (z.numerator * 10 ** digits) // z.denominator
    return "%d.%0*d" % (n // 10 ** digits, digits, n % 10 ** digits)


def good_enclosure(mo, r):
    """outward enclosure of G: pieces [Lt_lo/k^2, Ut_hi/k^2] until consecutive pieces overlap, then [0, Ut_hi/k^2]."""
    Lt_lo = ln_iv((mo + r) / (1 - r))[0]
    Ut_hi = ln_iv((1 - r) / r)[1]
    pieces, k = [], 1
    while True:
        pieces.append((Lt_lo / (k * k), Ut_hi / (k * k)))
        # piece k+1 overlaps piece k iff Ut/(k+1)^2 >= Lt/k^2; from then on all later pieces chain down to 0
        if Ut_hi / ((k + 1) ** 2) >= Lt_lo / (k * k):
            pieces.append((F(0), Ut_hi / (k * k)))
            break
        k += 1
    return pieces


def dist_outside(lo, hi, pieces):
    """None if [lo, hi] meets some piece, else the distance from [lo, hi] to the union of the pieces."""
    best = None
    for a, b in pieces:
        if hi >= a and lo <= b:
            return None
        dd = a - hi if hi < a else lo - b
        best = dd if best is None else min(best, dd)
    return best


def main():
    LMAX, mo = int(sys.argv[1]), int(sys.argv[2])
    r = F(int(sys.argv[3]), int(sys.argv[4]))
    p, pp = int(sys.argv[5]), int(sys.argv[6])
    D = sorted(int(t) for t in sys.argv[7].split(','))
    lp, lpp = ln_iv(F(p)), ln_iv(F(pp))
    Clo, Chi = sqrt_iv(lp[0] * lpp[0], lp[1] * lpp[1])
    Clo, Chi = 2 * Clo, 2 * Chi
    pieces = good_enclosure(mo, r)
    xl, xh = F(1, max(D) + 1), F(1, min(D))
    yl, yh = xl, xh
    worst = None
    count = 0
    for d in D:
        # convergent value C/(d+x+y)
        lo, hi = Clo / (d + xh + yh), Chi / (d + xl + yl)
        dd = dist_outside(lo, hi, pieces)
        count += 1
        if dd is None:
            print('FAIL convergent d=%d range [%s, %s]' % (d, float(lo), float(hi)))
            return
        worst = dd if worst is None else min(worst, dd)
        for l in range(1, LMAX + 1):
            for m in range(0, l * (d + 1) + 1):
                if math.gcd(m, l) != 1:
                    continue
                s_lo, s_hi = m - l * (d + yh), m - l * (d + yl)
                if s_lo <= 0 <= s_hi:
                    print('FAIL sign change d=%d l=%d m=%d' % (d, l, m))
                    return
                a_lo, a_hi = (s_lo, s_hi) if s_lo > 0 else (-s_hi, -s_lo)
                num_lo, num_hi = m + l * xl, m + l * xh
                if num_lo <= 0:
                    print('FAIL zero numerator d=%d l=%d m=%d' % (d, l, m))
                    return
                lo = Clo * num_lo * a_lo / (d + xh + yh)
                hi = Chi * num_hi * a_hi / (d + xl + yl)
                dd = dist_outside(lo, hi, pieces)
                count += 1
                if dd is None:
                    print('FAIL candidate d=%d l=%d m=%d range [%.6f, %.6f]' % (d, l, m, float(lo), float(hi)))
                    return
                worst = min(worst, dd)
    print('PASS LMAX=%d m=%d r=%s {%d,%d} D=%s: %d values, all outside G; smallest distance cut down %s; '
          'G pieces %s' % (LMAX, mo, r, p, pp, D, count, cutdown(worst),
                          [(cutdown(a, 6), cutdown(b, 6)) for a, b in pieces]))


main()
