"""Claude, Wednesday 2026-12-09 (Phoenix): INDEPENDENT replay of the exact graph elimination (cf_graph_exact.py of ThreePrimesIII 3.15).

Same mathematics (good set G of a pair {p,pp} at radius r and zone order m; triples (e, d, f) of partial quotients; candidates
convergent and b = m' q_k + l q_(k-1), l <= LMAX; graph on pairs; pruning; digit-set iteration; success when the pruned graph is empty
or every vertex has one successor), different code and arithmetic:
* logarithms: integers scaled by 2^P from atanh series (no Decimal), error margin E units each;
* C = 2 sqrt(ln p ln pp): integer square roots of the margin products;
* L = ln((m+r)/(1-r)) rounded up + EPS, U = ln((1-r)/r) rounded down - EPS (EPS = 1e-6 as in the article's programs), from integer logs;
* tail ranges: fixed point of  X_l = 1/(s2 + X_h), X_h = 1/(s1 + X_l)  iterated with outward rounding to the grid 2^-160 (the first
  program used the grid 10^-30);
* the slack of a good triple is the largest distance of the value interval from the boundary of one piece of G (merged pieces);
  the smallest slack over all good triples used is reported, cut down to 12 decimals.
Usage: python -I replay_graph_int.py LMAX m r_num r_den p pp"""
import sys, math
from fractions import Fraction as F

LMAX, MO, RN, RD, PL, PP = [int(a) for a in sys.argv[1:7]]
r = F(RN, RD)
P = 400
S = 1 << P
E = 16
GRID = 1 << 160


def atanh_frac(a, b):
    x = (S * a) // b
    a2, b2 = a * a, b * b
    term, total, n = x, x, 1
    while term:
        term = (term * a2) // b2
        total += term // (2 * n + 1)
        n += 1
    return total


L2 = 2 * atanh_frac(1, 3)


def ln_int(n):
    k = max(0, round(math.log2(n)))
    if n == 2 ** k:
        return k * L2
    return k * L2 + 2 * atanh_frac(abs(n - 2 ** k), n + 2 ** k) * (1 if n > 2 ** k else -1)


def ln_ratio(a, b):
    return ln_int(a) - ln_int(b)


def down(z):
    return F((z.numerator * GRID) // z.denominator, GRID)


def up(z):
    return F(-((-z.numerator * GRID) // z.denominator), GRID)


EPS = F(1, 10 ** 6)
LP, LPP = ln_int(PL), ln_int(PP)
Clo = F(2 * math.isqrt((LP - E) * (LPP - E)), S)
Chi = F(2 * (math.isqrt((LP + E) * (LPP + E)) + 1), S)
num_L, den_L = MO * RD + RN, RD - RN          # (m+r)/(1-r) = (m rd + rn)/(rd - rn)
Lt = F(ln_ratio(num_L, den_L) + E, S) + EPS
Ut = F(ln_ratio(RD - RN, RN) - E, S) - EPS

pieces, k = [], 1
while True:
    pieces.append([Lt / (k * k), Ut / (k * k)])
    if k > 1 and F((k + 1) ** 2, k * k) <= Ut / Lt:
        pieces.append([F(0), Ut / (k * k)])
        break
    k += 1
pieces.sort()
merged = []
for a, b in pieces:
    if merged and a <= merged[-1][1]:
        merged[-1][1] = max(merged[-1][1], b)
    else:
        merged.append([a, b])
T = merged[0][1]
D0 = int(Chi / T) + 1


def slack(lo, hi):
    """largest distance of [lo, hi] from the boundary of one merged piece containing it, or None"""
    best = None
    for a, b in merged:
        if a < lo and hi < b:
            sl = min(lo - a, b - hi)
            best = sl if best is None or sl > best else best
    return best


def cutdown(z, digits=12):
    n = (z.numerator * 10 ** digits) // z.denominator
    return '%d.%0*d' % (n // 10 ** digits, digits, n % 10 ** digits)


def run():
    if D0 > 120:
        return 'too many digits (%d)' % D0
    digits = set(range(1, D0 + 1))
    minslack = None
    for it in range(30):
        s1, s2 = min(digits), max(digits)
        Xl, Xh = F(0), F(1)
        for _ in range(80):
            nl, nh = down(1 / (s2 + Xh)), up(1 / (s1 + Xl))
            if nl == Xl and nh == Xh:
                break
            Xl, Xh = nl, nh
        rng = {e: (down(1 / (e + Xh)), up(1 / (e + Xl))) for e in digits}
        edges = set()
        for e in digits:
            xl, xh = rng[e]
            for d in digits:
                for f_ in digits:
                    yl, yh = rng[f_]
                    best = slack(Clo / (d + xh + yh), Chi / (d + xl + yl))
                    if best is None:
                        for l in range(1, LMAX + 1):
                            if best is not None:
                                break
                            for mm in range(0, l * (d + 1) + 1):
                                if math.gcd(mm, l) != 1:
                                    continue
                                if mm - l * (d + yh) <= 0 <= mm - l * (d + yl):
                                    continue
                                vals = [(mm + l * x) * abs(mm - l * (d + y)) / (d + y + x) for x in (xl, xh) for y in (yl, yh)]
                                lo, hi = min(vals), max(vals)
                                if lo > 0:
                                    best = slack(Clo * lo, Chi * hi)
                                    if best is not None:
                                        break
                    if best is None:
                        edges.add(((e, d), (d, f_)))
                    else:
                        minslack = best if minslack is None else min(minslack, best)
        keep = {(e, d) for e in digits for d in digits}
        while True:
            out_ = {u for (u, v) in edges if u in keep and v in keep}
            in_ = {v for (u, v) in edges if u in keep and v in keep}
            new = keep & out_ & in_
            if new == keep:
                break
            keep = new
        if not keep:
            return 'CERTIFIED (empty), smallest slack %s' % cutdown(minslack)
        kept = {(u, v) for (u, v) in edges if u in keep and v in keep}
        od = {}
        for (u, v) in kept:
            od[u] = od.get(u, 0) + 1
        if all(c == 1 for c in od.values()):
            return 'CERTIFIED (eventually periodic: %s), smallest slack %s' % (sorted(keep), cutdown(minslack))
        newS = {d for (e, d) in keep}
        if newS == digits:
            return 'not certified: digits %s' % sorted(digits)
        digits = newS
    return 'no convergence'


print('LMAX=%d m=%d r=%s {%d,%d}: %s' % (LMAX, MO, r, PL, PP, run()))
