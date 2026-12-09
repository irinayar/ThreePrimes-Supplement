"""Claude, Tuesday 2026-12-08 (Phoenix): finite-depth good pairs along the actual continued fraction of
beta = sqrt(log 3 / log 2), for several radii r and zone orders m (pair {2,3}).

For each index k (convergent p_k/q_k, next partial quotient d = a_(k+1)) the candidates are
  b = q_k (the convergent) and the semiconvergents b = m' q_k + q_(k-1) with 1 <= m' <= min(d, 3) or d-2 <= m' <= d-1,
with a the matching numerator.  g = |b^2 log 3 - a^2 log 2| is enclosed exactly (logarithms from Decimal at
precision 2*digits(q_max)+60, enclosure radius 10^(5-P), plus rounding of the stored value).  The pair of levels
2^((j a)^2), 3^((j b)^2) is good for (r, m) if  L < j^2 g_lo  and  j^2 g_hi < U  for some integer j >= 1, where
L = log((m+r)/(1-r)) and U = log((1-r)/r) (enclosed outward).  By the dead zones and the transfer lemma the window
[r Q, (m+1-r) Q] (Q the smaller level) then contains no witness up to the target shifts.
Usage: python -I finite_depth.py DIGITS"""
import sys, math
from fractions import Fraction as F
from decimal import Decimal, getcontext

DIG = int(sys.argv[1])
getcontext().prec = DIG
b0 = (Decimal(3).ln() / Decimal(2).ln()).sqrt()
rad = F(1, 10 ** (DIG - 5))
v = F(b0)


def cf(x):
    o = []
    n, d = x.numerator, x.denominator
    while d:
        a = n // d
        o.append(a)
        n, d = d, n - a * d
    return o


c1, c2 = cf(v - rad), cf(v + rad)
n = 0
while c1[n] == c2[n]:
    n += 1
dg = c1[:n - 1]
p = [dg[0], dg[0] * dg[1] + 1]
q = [1, dg[1]]
for i in range(2, len(dg)):
    p.append(dg[i] * p[-1] + p[-2])
    q.append(dg[i] * q[-1] + q[-2])
K = len(dg) - 2                      # convergents 0..K-1 have a next partial quotient dg[k+1]
PM = 2 * len(str(q[K])) + 80
getcontext().prec = PM
radM = F(1, 10 ** (PM - 5))
l2, l3 = F(Decimal(2).ln()), F(Decimal(3).ln())

# candidate list: (k, b, a, g_lo, g_hi) with g rounded to 40 significant digits outward
cands = []
for k in range(1, K):
    d = dg[k + 1]
    ms = sorted({m for m in range(1, min(d, 3) + 1)} | {m for m in range(max(1, d - 2), d)})
    pairs = [(q[k], p[k])] + [(m * q[k] + q[k - 1], m * p[k] + p[k - 1]) for m in ms]
    for b, a in pairs:
        gv = abs(b * b * l3 - a * a * l2)
        err = (b * b + a * a) * radM
        lo, hi = gv - err, gv + err
        if lo <= 0:
            continue
        e = 10 ** 40
        lo_r = F(int(lo * e), e) if lo < 1 else F(int(lo * 10 ** 30), 10 ** 30)
        lo_r = F(math.floor(lo * e), e)
        hi_r = F(math.ceil(hi * e), e)
        cands.append((k, b, a, lo_r, hi_r))
print('certified partial quotients:', len(dg), '; convergent indices used: 1..%d; candidates: %d' % (K - 1, len(cands)))

getcontext().prec = 60
rad60 = F(1, 10 ** 50)


def lnF(x):
    getcontext().prec = 60
    return F((Decimal(x.numerator) / Decimal(x.denominator)).ln())


radii = [(F(1, 5), [2]), (F(3, 20), [2, 3, 4]), (F(1, 10), [2, 3, 4, 5, 6, 7]), (F(1, 20), list(range(5, 18))),
         (F(1, 50), list(range(12, 48))), (F(1, 100), list(range(28, 98)))]
print('r m bound(m+1-r)/r good_k_count last_k digits_of_b_last smallest_slack')
for r, ms in radii:
    U = lnF((1 - r) / r) - rad60
    for m in ms:
        Lm = lnF((m + r) / (1 - r)) + rad60
        if Lm >= U:
            print(r, m, 'empty interval')
            continue
        good = {}
        for (k, b, a, glo, ghi) in cands:
            j = max(1, math.isqrt(int(Lm / ghi)))
            while j * j * glo <= Lm:
                j += 1
            if j * j * ghi < U:
                sl = min(j * j * glo - Lm, U - j * j * ghi)
                if k not in good or sl > good[k][1]:
                    good[k] = (len(str(b)), sl)
        if good:
            lk = max(good)
            print('%s %d %s %d %d %d %.3g' % (r, m, (m + 1 - r) / r, len(good), lk, good[lk][0],
                                             float(min(s for _, s in good.values()))))
        else:
            print('%s %d %s 0 - - -' % (r, m, (m + 1 - r) / r))
