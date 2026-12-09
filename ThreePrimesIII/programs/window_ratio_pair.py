"""Claude, Tuesday 2026-12-08 (Phoenix): the full witness-free window of a good pair of levels, along the continued
fraction of beta = sqrt(log 3/log 2) (pair {2,3}).

Two levels Q < uQ of different bases with u <= (1-r)/r: every point of [rQ, (1-r)uQ] lies in a dead zone of Q (orders
0, 1, ...) or in the zone of order 0 of uQ, because each gap [(i-r)Q, (i+r)Q] of the zones of Q starts above
(1-r)Q >= ruQ.  If t = (1-r)u falls inside a zone [i+r, i+1-r] of Q, the window extends to (i+1-r)Q.  So the window
ratio is R(u) = ext((1-r)u)/r with ext(t) = i+1-r if i+r <= t <= i+1-r, else t; sup over u < (1-r)/r is
S(r) = ext((1-r)^2/r)/r (not attained when (1-r)^2/r is the left end of a zone).

Candidates and exact enclosures of g as in finite_depth.py (fd_core.py, same code).  For each candidate the largest j
with j^2 g_hi < log((1-r)/r) - 1e-50 is used (largest u), u_lo = exp(j^2 g_lo) rounded down (60-digit Decimal exp,
minus 1e-45), and R_lo = ext((1-r) u_lo)/r is a certified lower bound of the window ratio of that pair.
Usage: python -I window_ratio_pair.py DIGITS p pp  (pair {p, pp}, beta = sqrt(log pp / log p))"""
import sys, math
from fractions import Fraction as F
from decimal import Decimal, getcontext
PL, PP = int(sys.argv[2]), int(sys.argv[3])
sys.argv = [sys.argv[0], sys.argv[1]]
exec(open('fd_core_pair.py', encoding='utf-8').read())


def ln_lo(x):
    getcontext().prec = 60
    return F((Decimal(x.numerator) / Decimal(x.denominator)).ln()) - F(1, 10 ** 50)


def exp_lo(y):
    getcontext().prec = 60
    return F((Decimal(y.numerator) / Decimal(y.denominator)).exp()) - F(1, 10 ** 45)


def ext(t, r):
    i = math.floor(t - r)            # candidate zone index with i + r <= t
    if i >= 0 and i + r <= t <= i + 1 - r:
        return i + 1 - r
    return t


def sup_ratio(r):
    t = (1 - r) ** 2 / r
    i = math.floor(t - r)
    if i >= 0 and i + r < t <= i + 1 - r:
        return (i + 1 - r) / r, 'attained'
    return t / r, 'supremum'


radii = [F(1, 5), F(3, 20), F(1, 10), F(1, 20), F(1, 50), F(1, 100)]
print('r S(r) best_R_lo k_best digits_best | thresholds: last k with R_lo >= S - delta, delta = 1, 0.1, 0.01 (digits)')
for r in radii:
    U = ln_lo((1 - r) / r)
    S, kind = sup_ratio(r)
    best = (F(0), None, None)
    lastk = {}
    zone_end = None
    for (k, b, a, glo, ghi) in cands:
        j = math.isqrt(int(U / ghi)) + 1
        while j >= 1 and j * j * ghi >= U:
            j -= 1
        if j < 1:
            continue
        u = exp_lo(j * j * glo)
        R = ext((1 - r) * u, r) / r
        if R > best[0]:
            best = (R, k, len(str(b)))
        for delta in (F(1), F(1, 10), F(1, 100)):
            if R >= S - delta:
                lastk[delta] = max(lastk.get(delta, (0, 0)), (k, len(str(b))))
    th = ' '.join('%s:%s' % (d, ('k=%d(%d)' % lastk[d]) if d in lastk else '-') for d in (F(1), F(1, 10), F(1, 100)))
    print('%s %s(%s) %.6f %s %s | %s' % (r, float(S), kind, float(best[0]), best[1], best[2], th))
