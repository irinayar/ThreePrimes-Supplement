"""Claude, Wednesday 2026-12-09 (Phoenix): INDEPENDENT replay of the zone-order counts (Table 8 of ThreePrimesIII) - derived from replay_window_int.py (same candidate list), then (replay of the full-window values, Tables 9 and 10 of
ThreePrimesIII) for the pair {p, pp} with integer fixed-point logarithms (atanh series), integer square roots and
integer continued fractions; no Decimal, no Fraction logarithms, no floating point in the certified comparisons.

* ln n for a small integer n: ln n = k ln 2 + 2 atanh((n - 2^k)/(n + 2^k)) with 2^k the power of two nearest to n.
* beta = sqrt(ln pp / ln p) enclosed by integer square roots; partial quotients where both end-point CFs agree.
* candidates for k < K: convergent (q_k, p_k) and semiconvergents (m q_k + q_(k-1), m p_k + p_(k-1)),
  m in [1, min(d,3)] U [max(1,d-2), d-1], d = a_(k+1)   (as in finite_depth.py).
* for each radius r = rn/rd: U = ln((rd - rn)/rn); the largest j with j^2 g_hi < U - 2E; u_lo = exp(j^2 g_lo) rounded
  down (exp by integer Taylor at 100 bits), t = (1-r) u_lo, R_lo = ext(t)/r with ext(t) = i+1-r if i+r <= t <= i+1-r.
Prints, per radius: S(r), best R_lo with (k, digits of q_k), and the last k with R >= S-1, S-0.1, S-0.01.
Usage: python -I replay_window_int.py DIGITS p pp"""
import sys, math
from fractions import Fraction as F

DIG, PL, PP = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
P = int(DIG * 3.33 * 1.05) + 300
S = 1 << P
E = 64


def atanh_frac(a, b):
    """atanh(a/b) * S for 0 < a/b < 1, truncation error a few units."""
    x = (S * a) // b
    a2, b2 = a * a, b * b
    term = x
    total = x
    n = 1
    while term:
        term = (term * a2) // b2
        total += term // (2 * n + 1)
        n += 1
    return total


L2 = 2 * atanh_frac(1, 3)


def ln_int(n):
    if n == 1:
        return 0
    k = max(0, round(math.log2(n)))
    if n == 2 ** k:
        return k * L2
    return k * L2 + 2 * atanh_frac(abs(n - 2 ** k), n + 2 ** k) * (1 if n > 2 ** k else -1)


LP, LPP = ln_int(PL), ln_int(PP)
lo_sq = ((LPP - E) * S) // (LP + E)
hi_sq = ((LPP + E) * S) // (LP - E) + 1
lo, hi = math.isqrt(lo_sq * S), math.isqrt(hi_sq * S) + 1


def cf_int(num, den):
    out = []
    while den:
        a = num // den
        out.append(a)
        num, den = den, num - a * den
    return out


c1, c2 = cf_int(lo, S), cf_int(hi, S)
n = 0
while c1[n] == c2[n]:
    n += 1
dg = c1[:n - 1]
K = len(dg) - 2
p = [dg[0], dg[0] * dg[1] + 1]
q = [1, dg[1]]
for i in range(2, len(dg)):
    p.append(dg[i] * p[-1] + p[-2])
    q.append(dg[i] * q[-1] + q[-2])
print('pair {%d,%d}: certified partial quotients %d; convergent indices 1..%d' % (PL, PP, len(dg), K - 1))

cands = []
for k in range(1, K):
    d = dg[k + 1]
    ms = sorted(set(range(1, min(d, 3) + 1)) | set(range(max(1, d - 2), d)))
    for b, a in [(q[k], p[k])] + [(m * q[k] + q[k - 1], m * p[k] + p[k - 1]) for m in ms]:
        g = abs(b * b * LPP - a * a * LP)
        err = (b * b + a * a) * E
        if g - err > 0:
            cands.append((k, b, a, g - err, g + err))
LIM = int(sys.argv[4]) if len(sys.argv) > 4 else None
if LIM is not None:
    cands = [c for c in cands if c[0] <= LIM]
    print('restricted to k <= %d' % LIM)
print('candidates:', len(cands))


radii = [((1, 5), [2]), ((3, 20), [2, 3, 4]), ((1, 10), [2, 3, 4, 5, 6, 7]), ((1, 20), list(range(5, 18))),
         ((1, 50), list(range(12, 48))), ((1, 100), list(range(28, 98)))]
print('r m bound(m+1-r)/r good_k_count last_k digits_of_b_last')
for (rn, rd), ms in radii:
    r = F(rn, rd)
    U = ln_int(rd - rn) - ln_int(rn) - 2 * E
    for m in ms:
        Lm = ln_int(m * rd + rn) - ln_int(rd - rn) + 2 * E
        if Lm >= U:
            print(r, m, 'empty interval')
            continue
        good = {}
        for (k, b, a, glo, ghi) in cands:
            j = max(1, math.isqrt(Lm // ghi))
            while j * j * glo <= Lm:
                j += 1
            if j * j * ghi < U:
                good[k] = len(str(b))
        if good:
            lk = max(good)
            print('%s %d %s %d %d %d' % (r, m, (m + 1 - r) / r, len(good), lk, good[lk]))
        else:
            print('%s %d %s 0 - -' % (r, m, (m + 1 - r) / r))
