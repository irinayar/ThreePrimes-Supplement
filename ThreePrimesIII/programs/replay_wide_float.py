"""Claude, Wednesday 2026-12-09 (Phoenix): FLOAT-PREFILTERED variant of the two-stage exact elimination (decisions in doubt are passed to the exact test; slacks are not tracked for decisions made in floats). Original: INDEPENDENT replay of the two-stage exact elimination (cf_graph_wide_exact.py of ThreePrimesIII 3.15: triples, then five-term windows).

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
    if z is None:
        return 'n/a (float prefilter)'
    n = (z.numerator * 10 ** digits) // z.denominator
    return '%d.%0*d' % (n // 10 ** digits, digits, n % 10 ** digits)


def run():
    import itertools
    if D0 > 120:
        return 'too many digits (%d)' % D0
    digits = set(range(1, D0 + 1))
    minslack = [None]

    def good_exact(d, xl, xh, yl, yh):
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
        if best is not None:
            minslack[0] = best if minslack[0] is None else min(minslack[0], best)
            return True
        return False

    EPSF = 1e-9
    mp = [(float(a), float(b)) for a, b in merged]
    cl, ch = float(Clo), float(Chi)

    def classify(lo, hi):
        unc = False
        for a, b in mp:
            if a + EPSF < lo and hi < b - EPSF:
                return 1
            if a - EPSF < lo and hi < b + EPSF:
                unc = True
        return 2 if unc else 0

    fcache = {}

    def fl(z):
        v = fcache.get(z)
        if v is None:
            v = fcache[z] = float(z)
        return v

    def good(d, xl, xh, yl, yh):
        fxl, fxh, fyl, fyh = fl(xl), fl(xh), fl(yl), fl(yh)
        c = classify(cl / (d + fxh + fyh), ch / (d + fxl + fyl))
        if c == 1:
            return True
        unc = c == 2
        for l in range(1, LMAX + 1):
            for mm in range(0, l * (d + 1) + 1):
                if math.gcd(mm, l) != 1:
                    continue
                a_, b_ = mm - l * (d + fyh), mm - l * (d + fyl)
                if a_ <= 0 <= b_:
                    if a_ < -EPSF and b_ > EPSF:
                        continue
                    unc = True
                    continue
                if a_ - EPSF <= 0 <= b_ + EPSF:
                    unc = True
                    continue
                vals = [(mm + l * x) * abs(mm - l * (d + y)) / (d + y + x) for x in (fxl, fxh) for y in (fyl, fyh)]
                lo, hi = min(vals), max(vals)
                if lo <= 1e-12:
                    unc = True
                    continue
                c = classify(cl * lo, ch * hi)
                if c == 1:
                    return True
                if c == 2:
                    unc = True
        if unc:
            return good_exact(d, xl, xh, yl, yh)
        return False

    def tail_range(dg):
        s1, s2 = min(dg), max(dg)
        Xl, Xh = F(0), F(1)
        for _ in range(80):
            nl, nh = down(1 / (s2 + Xh)), up(1 / (s1 + Xl))
            if nl == Xl and nh == Xh:
                break
            Xl, Xh = nl, nh
        return Xl, Xh

    def prune(edges, verts):
        keep = set(verts)
        while True:
            out_ = {u for (u, v) in edges if u in keep and v in keep}
            in_ = {v for (u, v) in edges if u in keep and v in keep}
            new = keep & out_ & in_
            if new == keep:
                return keep
            keep = new

    for it in range(30):
        Xl, Xh = tail_range(digits)
        rng = {e: (down(1 / (e + Xh)), up(1 / (e + Xl))) for e in digits}
        edges = {((e, d), (d, f_)) for e in digits for d in digits for f_ in digits
                 if not good(d, rng[e][0], rng[e][1], rng[f_][0], rng[f_][1])}
        keep = prune(edges, {(e, d) for e in digits for d in digits})
        if not keep:
            return 'CERTIFIED at stage 1, smallest slack %s' % cutdown(minslack[0])
        newS = {d for (e, d) in keep}
        if newS == digits:
            break
        digits = newS
    else:
        return 'no convergence'
    Xl, Xh = tail_range(digits)

    def two(e, e2):
        lo = down(1 / (e + up(1 / (e2 + Xl))))
        hi = up(1 / (e + down(1 / (e2 + Xh))))
        return lo, hi

    pairs = set(keep)
    wedges = set()
    succ = {}
    for (a, b) in pairs:
        succ.setdefault(a, []).append(b)
    twocache = {}

    def two_c(e, e2):
        if (e, e2) not in twocache:
            twocache[(e, e2)] = two(e, e2)
        return twocache[(e, e2)]

    # same set of (e2, e, d, f, f2) as the full product with the membership filter, enumerated along the paths of the pair graph
    for (e2, e) in sorted(pairs):
        for d in succ.get(e, ()):
            if (e, d) not in pairs:
                continue
            for f_ in succ.get(d, ()):
                for f2 in succ.get(f_, ()):
                    (xl, xh), (yl, yh) = two_c(e, e2), two_c(f_, f2)
                    if not good(d, xl, xh, yl, yh):
                        wedges.add(((e2, e, d, f_), (e, d, f_, f2)))
    verts = {u for (u, v) in wedges} | {v for (u, v) in wedges}
    k2 = prune(wedges, verts)
    if not k2:
        return 'CERTIFIED at stage 2 (empty), digits %s, smallest slack %s' % (sorted(digits), cutdown(minslack[0]))
    ke = {(u, v) for (u, v) in wedges if u in k2 and v in k2}
    od = {}
    for (u, v) in ke:
        od[u] = od.get(u, 0) + 1
    if all(c == 1 for c in od.values()):
        return 'CERTIFIED at stage 2 (eventually periodic: %s), digits %s, smallest slack %s' % (sorted(k2), sorted(digits), cutdown(minslack[0]))
    return 'not certified: digits %s, %d vertices' % (sorted(digits), len(k2))


print('LMAX=%d m=%d r=%s {%d,%d}: %s' % (LMAX, MO, r, PL, PP, run()), flush=True)
