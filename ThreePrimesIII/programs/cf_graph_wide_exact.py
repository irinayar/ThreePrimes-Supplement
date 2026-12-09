"""Claude: exact rational version of the widened graph elimination (cf_graph_wide.py).
Stage 1 is the triple elimination of cf_graph_exact.py (outward-rounded logarithms and ranges of cf_elim_exact.py).
If it is stuck with digit set S and kept pairs, stage 2 uses five-term windows (e2, e, d, f, f2) = (a_(k-1), ..., a_(k+3)):
x = [0; e, e2, t], y = [0; f, f2, t'] with t, t' in the outward-rounded range [Xl, Xh] of [0; digits in S].
Prints the smallest slack over all good windows used, cut down.  Usage: python cf_graph_wide_exact.py LMAX m r_num r_den p p'"""
import sys, math, itertools, importlib.util, io, contextlib
from fractions import Fraction as F

spec = importlib.util.spec_from_file_location("cx", __file__.replace("cf_graph_wide_exact.py", "cf_elim_exact.py"))
sys_argv = sys.argv
sys.argv = ["cf_elim_exact.py", "1", "1", "5"]
with contextlib.redirect_stdout(io.StringIO()):
    cx = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cx)
sys.argv = sys_argv
EPS = cx.EPS


def cutdown(z, digits=12):
    n = (z.numerator * 10 ** digits) // z.denominator
    return "%d.%0*d" % (n // 10 ** digits, digits, n % 10 ** digits)


def prune(edges, verts):
    keep = set(verts)
    while True:
        outs = {u for (u, v) in edges if u in keep and v in keep}
        ins_ = {v for (u, v) in edges if u in keep and v in keep}
        new = keep & outs & ins_
        if new == keep:
            return keep
        keep = new


def certify(p, pp, mo, r, LMAX):
    lp, lpp = cx.ln_iv(F(p)), cx.ln_iv(F(pp))
    Clo, Chi = cx.sqrt_iv(lp[0] * lpp[0], lp[1] * lpp[1])
    Clo, Chi = 2 * Clo, 2 * Chi
    Lt = cx.ln_iv((mo + r) / (1 - r))[1] + EPS
    Ut = cx.ln_iv((1 - r) / r)[0] - EPS
    ivs, k = [], 1
    while True:
        ivs.append((Lt / (k * k), Ut / (k * k)))
        if k > 1 and F((k + 1) ** 2, k * k) <= Ut / Lt:
            ivs.append((F(0), Ut / (k * k)))
            break
        k += 1
    merged = []
    for a, b in sorted(ivs):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    T = merged[0][1]
    D0 = int(Chi / T) + 1
    if D0 > 120:
        return "too many digits"
    slack = [None]

    def inside(lo, hi):
        ins = [min(lo - a, b - hi) for a, b in merged if a < lo and hi < b]
        return max(ins) if ins else None

    def good(d, xl, xh, yl, yh):
        best = inside(Clo / (d + xh + yh), Chi / (d + xl + yl))
        if best is None:
            for l in range(1, LMAX + 1):
                for m in range(0, l * (d + 1) + 1):
                    if best is not None:
                        break
                    if math.gcd(m, l) != 1 and not (m == 0 and l == 1):
                        continue
                    if m - l * (d + yh) <= 0 <= m - l * (d + yl):
                        continue
                    vals = [(m + l * x) * abs(m - l * (d + y)) / (d + y + x) for x in (xl, xh) for y in (yl, yh)]
                    lo, hi = min(vals), max(vals)
                    if lo > 0:
                        best = inside(Clo * lo, Chi * hi)
        if best is not None:
            slack[0] = best if slack[0] is None else min(slack[0], best)
            return True
        return False

    def xrange_(S):
        s1, s2 = min(S), max(S)
        Xl, Xh = F(0), F(1)
        for _ in range(60):
            nl, nh = cx.down(1 / (s2 + Xh)), cx.up(1 / (s1 + Xl))
            if nl == Xl and nh == Xh:
                break
            Xl, Xh = nl, nh
        return Xl, Xh

    S = set(range(1, D0 + 1))
    for it in range(30):
        Xl, Xh = xrange_(S)
        rng = {e: (cx.down(1 / (e + Xh)), cx.up(1 / (e + Xl))) for e in S}
        edges = {((e, d), (d, f)) for e in S for d in S for f in S
                 if not good(d, rng[e][0], rng[e][1], rng[f][0], rng[f][1])}
        keep = prune(edges, {(e, d) for e in S for d in S})
        if not keep:
            return "CERTIFIED at stage 1, smallest slack cut down %s" % cutdown(slack[0])
        newS = {d for (e, d) in keep}
        if newS == S:
            break
        S = newS
    else:
        return "no convergence"
    # stage 2: five-term windows on the stuck digit set S
    Xl, Xh = xrange_(S)

    def r2(e, e2):
        lo = cx.down(1 / (e + cx.up(1 / (e2 + Xl))))
        hi = cx.up(1 / (e + cx.down(1 / (e2 + Xh))))
        return lo, hi
    pairs = set(keep)
    wedges = set()
    for e2, e, d, f, f2 in itertools.product(sorted(S), repeat=5):
        if not ((e2, e) in pairs and (e, d) in pairs and (d, f) in pairs and (f, f2) in pairs):
            continue
        (xl, xh), (yl, yh) = r2(e, e2), r2(f, f2)
        if not good(d, xl, xh, yl, yh):
            wedges.add(((e2, e, d, f), (e, d, f, f2)))
    verts = {u for (u, v) in wedges} | {v for (u, v) in wedges}
    k2 = prune(wedges, verts)
    if not k2:
        return "CERTIFIED at stage 2 (no infinite bad path), digits %s, smallest slack %.4g, cut down %s" % (sorted(S), float(slack[0]), cutdown(slack[0]))
    ke = {(u, v) for (u, v) in wedges if u in k2 and v in k2}
    od = {}
    for (u, v) in ke:
        od[u] = od.get(u, 0) + 1
    if all(c == 1 for c in od.values()):
        return "CERTIFIED at stage 2 (eventually periodic: %s), digits %s, smallest slack %.4g, cut down %s" % (
            sorted(k2), sorted(S), float(slack[0]), cutdown(slack[0]))
    return "not certified: digits %s, %d vertices" % (sorted(S), len(k2))


LMAX, mo = int(sys.argv[1]), int(sys.argv[2])
r = F(int(sys.argv[3]), int(sys.argv[4]))
p, pp = int(sys.argv[5]), int(sys.argv[6])
print("LMAX=%d m=%d r=%s {%d,%d}: %s" % (LMAX, mo, r, p, pp, certify(p, pp, mo, r, LMAX)), flush=True)
