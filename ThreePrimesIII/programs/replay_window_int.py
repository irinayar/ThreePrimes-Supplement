"""Claude, Wednesday 2026-12-09 (Phoenix): INDEPENDENT replay of the full-window values (Tables 9 and 10 of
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
print('candidates:', len(cands))

SH = 120                                    # exp at 120-bit fixed point
ONE = 1 << SH


def exp_lo_fixed(y_fixedP):
    """exp(y) * 2^SH rounded down (minus 8 units), y given as an integer scaled by S."""
    y = (y_fixedP << SH) // S
    m = 12
    y >>= m
    term, tot, i = ONE, ONE, 1
    while term:
        term = (term * y) // (ONE * i)
        tot += term
        i += 1
    for _ in range(m):
        tot = (tot * tot) >> SH
    return tot - (1 << (m + 8))


for (rn, rd) in [(1, 5), (3, 20), (1, 10), (1, 20), (1, 50), (1, 100)]:
    r = F(rn, rd)
    U = ln_int(rd - rn) - ln_int(rn) - 2 * E
    t0 = (1 - r) ** 2 / r
    i0 = math.floor(t0 - r)
    Ssup = (i0 + 1 - r) / r if (i0 >= 0 and i0 + r < t0 <= i0 + 1 - r) else t0 / r
    best = (F(0), None, None)
    last = {}
    for (k, b, a, glo, ghi) in cands:
        j = math.isqrt(U // ghi) + 1
        while j >= 1 and j * j * ghi >= U:
            j -= 1
        if j < 1:
            continue
        u = F(exp_lo_fixed(j * j * glo), ONE)
        t = (1 - r) * u
        i = math.floor(t - r)
        ext = (i + 1 - r) if (i >= 0 and i + r <= t <= i + 1 - r) else t
        R = ext / r
        if R > best[0]:
            best = (R, k, len(str(b)))
        for dl in (F(1), F(1, 10), F(1, 100)):
            if R >= Ssup - dl:
                last[dl] = max(last.get(dl, (0, 0)), (k, len(str(b))))
    th = ' '.join('%s:%s' % (d_, ('k=%d(%d)' % last[d_]) if d_ in last else '-') for d_ in (F(1), F(1, 10), F(1, 100)))
    print('%s S=%.4f best_R_lo=%.6f k=%s digits=%s | %s' % (r, float(Ssup), float(best[0]), best[1], best[2], th))
