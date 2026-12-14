"""Certified continued fractions of theta = sqrt(ln p'/ln p) for the six ordered pairs of bases, up to denominators >= 10^1002: integer enclosures of ln 2, ln 3, ln 5 (artanh series,
scale S = 10^2600, explicit errors), an enclosure [lo, hi] of theta (integer square roots, outward rounding), and the continued fraction of both endpoints simultaneously
(a partial quotient is certified when the floors agree).  Compared with the partial quotients of the decimal computation (2400 digits) used in the enumeration."""
import sys, time
from fractions import Fraction
from math import isqrt
from decimal import Decimal as D, getcontext
t0 = time.time()
S = 10 ** 2600
def atanh_inv(k):
    t = S // k; tot = t; i = 0; k2 = k * k; err = 1
    while t > 0:
        i += 1
        t //= k2; err += 2
        tot += t // (2 * i + 1); err += 1
    return tot, err + 3
a3, e3 = atanh_inv(3); a5, e5 = atanh_inv(5); a9, e9 = atanh_inv(9)
ln2 = 2 * a3; e2 = 2 * e3
ln3 = ln2 + 2 * a5; e_3 = e2 + 2 * e5
ln5 = 2 * ln2 + 2 * a9; e_5 = 2 * e2 + 2 * e9
EL = 4 * max(e2, e_3, e_5)
LN = {2: ln2, 3: ln3, 5: ln5}
# decimal partial quotients (as in the enumeration)
getcontext().prec = 2400
dln = {p: D(p).ln() for p in (2, 3, 5)}
def dec_quot(p, pp, bmax):
    x = (dln[pp] / dln[p]).sqrt(); a0 = int(x); frac = x - a0
    q0, q1 = 0, 1; out = [a0]
    while q1 <= bmax and frac != 0:
        x = 1 / frac; a = int(x); frac = x - a
        q0, q1 = q1, a * q1 + q0; out.append(a)
    return out
BMAX = 10 ** 1002
allok = True
for p in (2, 3, 5):
    for pp in (2, 3, 5):
        if p == pp: continue
        # enclosure of theta: sqrt(A / B), A = ln pp, B = ln p
        A_lo, A_hi = LN[pp] - EL, LN[pp] + EL
        B_lo, B_hi = LN[p] - EL, LN[p] + EL
        th_lo = isqrt(A_lo * S * S // B_hi)
        th_hi = isqrt((A_hi * S * S + B_lo - 1) // B_lo) + 1
        lo = Fraction(th_lo, S); hi = Fraction(th_hi, S)
        quots = []; q0, q1 = 0, 1; cert = True
        while True:
            a = lo.numerator // lo.denominator
            if hi.numerator // hi.denominator != a:
                cert = False; break
            quots.append(a)
            q0, q1 = q1, a * q1 + q0
            if q1 > BMAX: break
            nlo = 1 / (hi - a); nhi = 1 / (lo - a)
            lo, hi = nlo, nhi
        dq = dec_quot(p, pp, 10 ** 1000)
        # compare the common prefix
        n = min(len(quots), len(dq))
        same = quots[:n] == dq[:n]
        print('theta = sqrt(ln %d / ln %d): certified quotients %d (last denominator ~1e%d), decimal quotients %d, common prefix identical: %s, all certified up to the cutoff: %s' % (
            pp, p, len(quots), len(str(q1)) - 1, len(dq), same, cert))
        allok = allok and same and cert
print('all six certified and identical:', allok, ' time %.1f s' % (time.time() - t0))
