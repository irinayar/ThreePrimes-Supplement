"""Claude, Tuesday 2026-12-08 (Phoenix): certified partial quotients of beta = sqrt(log 3 / log 2) and the good
pairs of levels they give at r = 1/5, m = 2 (witness-free windows of ratio (3-r)/r = 14), pair {2,3}.

Exactness: beta is enclosed in [lo, hi] (Fractions) from Decimal logarithms and square roots at precision P,
widened by 10^(5-P); a partial quotient is certified when the continued fractions of lo and hi agree up to it
(all numbers in [lo, hi] then share it), the last common one excluded.  For a convergent a/b with next partial
quotient >= 46, g = |b^2 log 3 - a^2 log 2| is enclosed at precision 2*digits(b)+60, and j is the least integer
with j^2 g >= log 2.75; the pair is certified good if  log 2.75 < j^2 g_lo  and  j^2 g_hi < log 4  (the enclosure
of the logarithms is itself widened by 10^(5-P)).
Usage: python -I cf46.py DIGITS"""
import sys, math
from fractions import Fraction as F
from decimal import Decimal, getcontext

DIG = int(sys.argv[1])


def enclose_beta(P):
    getcontext().prec = P
    l2, l3 = Decimal(2).ln(), Decimal(3).ln()
    b = (l3 / l2).sqrt()
    rad = F(1, 10 ** (P - 5))
    v = F(b)
    return v - rad, v + rad


def cf(x, n):
    out = []
    num, den = x.numerator, x.denominator
    while den and len(out) < n:
        a = num // den
        out.append(a)
        num, den = den, num - a * den
    return out


lo, hi = enclose_beta(DIG)
c1, c2 = cf(lo, 10 ** 9), cf(hi, 10 ** 9)
n = 0
while n < min(len(c1), len(c2)) and c1[n] == c2[n]:
    n += 1
digits = c1[:n - 1]          # certified partial quotients a_0, a_1, ..., a_(n-2)
print('certified partial quotients: %d (a_0..a_%d); max %d at index %d' % (
    len(digits), len(digits) - 1, max(digits[1:]), digits.index(max(digits[1:]), 1)))
# Gauss-Kuzmin comparison
big = [i for i in range(1, len(digits)) if digits[i] >= 46]
N = len(digits) - 1
print('partial quotients >= 46 among a_1..a_%d: %d (Gauss-Kuzmin expectation %.1f)' % (
    N, len(big), N * math.log2(1 + 1 / 46)))
for T in (55, 70):
    print('  >= %d: %d (expectation %.1f)' % (T, sum(1 for i in range(1, len(digits)) if digits[i] >= T),
                                             N * math.log2(1 + 1 / T)))

# convergents
p, q = [digits[0], digits[0] * digits[1] + 1], [1, digits[1]]
for i in range(2, len(digits)):
    p.append(digits[i] * p[-1] + p[-2]); q.append(digits[i] * q[-1] + q[-2])

rows = []
PM = 2 * len(str(q[max(big) - 1])) + 60 if big else 100
getcontext().prec = PM
radM = F(1, 10 ** (PM - 5))
l2M, l3M = F(Decimal(2).ln()), F(Decimal(3).ln())
L_hi = F((Decimal(11) / Decimal(4)).ln()) + radM
U_lo = F(Decimal(4).ln()) - radM
for idx in big:                  # a_(k+1) = digits[idx] with k = idx - 1: convergent p_(idx-1)/q_(idx-1)
    k = idx - 1
    a, b = p[k], q[k]
    gv = abs(b * b * l3M - a * a * l2M)
    err = (b * b + a * a) * radM
    g_lo, g_hi = gv - err, gv + err
    j = max(1, math.isqrt(int(L_hi / g_lo)))
    while j * j * g_lo <= L_hi:
        j += 1
    ok = (L_hi < j * j * g_lo) and (j * j * g_hi < U_lo)
    larger = '3' if b * b * l3M > a * a * l2M else '2'
    # log10 of the smaller level q = min(2^((ja)^2), 3^((jb)^2))
    lq = min((j * a) ** 2 * math.log10(2), (j * b) ** 2 * math.log10(3)) if len(str(a)) < 150 else None
    dig_b = len(str(b))
    rows.append((k, digits[idx], j, float(j * j * gv), ok, larger, dig_b, lq))
    if not ok:
        print('NOT CERTIFIED at k=%d' % k)
print('k (index of the convergent), a_(k+1), j, j^2 g, certified, larger level base, digits of q_k, log10 of smaller level')
for r_ in rows:
    print('%d %d %d %.6f %s %s %d %s' % (r_[0], r_[1], r_[2], r_[3], r_[4], r_[5], r_[6],
                                         ('%.4g' % r_[7]) if r_[7] is not None else '-'))
print('all certified: %s; count %d' % (all(r_[4] for r_ in rows), len(rows)))
last = rows[-1]
print('largest: k=%d, q_k has %d digits, so the smaller level is about 10^(%s) (log10 of log10 about %.2f)' % (
    last[0], last[6], 'c*10^%d' % (2 * last[6] - 2), 2 * (last[6] - 1)))
