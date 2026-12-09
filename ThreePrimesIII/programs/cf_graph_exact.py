"""Claude: exact rational version of the graph elimination (cf_elim_graph.py), with the outward-rounded logarithms and
ranges of cf_elim_exact.py.  Usage: python cf_graph_exact.py LMAX m r_num r_den p p'"""
import sys, math, importlib.util, io, contextlib
from fractions import Fraction as F

spec = importlib.util.spec_from_file_location("cx", __file__.replace("cf_graph_exact.py", "cf_elim_exact.py"))
sys_argv = sys.argv
sys.argv = ["cf_elim_exact.py", "1", "1", "5"]
with contextlib.redirect_stdout(io.StringIO()):
    cx = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cx)
sys.argv = sys_argv
EPS = cx.EPS


def cutdown(z, digits=12):
    """decimal string of z rounded DOWN to the given number of digits after the point"""
    n = (z.numerator * 10 ** digits) // z.denominator
    return "%d.%0*d" % (n // 10 ** digits, digits, n % 10 ** digits)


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
    S = set(range(1, D0 + 1))
    minslack = None

    def inside(lo, hi):
        nonlocal minslack
        ins = [min(lo - a, b - hi) for a, b in merged if a < lo and hi < b]
        if ins:
            sl = max(ins)
            return sl
        return None

    for it in range(30):
        s1, s2 = min(S), max(S)
        Xl, Xh = F(0), F(1)
        for _ in range(60):
            nl, nh = cx.down(1 / (s2 + Xh)), cx.up(1 / (s1 + Xl))
            if nl == Xl and nh == Xh:
                break
            Xl, Xh = nl, nh
        rng = {e: (cx.down(1 / (e + Xh)), cx.up(1 / (e + Xl))) for e in S}
        edges = set()
        for e in S:
            xl, xh = rng[e]
            for d in S:
                for fq in S:
                    yl, yh = rng[fq]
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
                    if best is None:
                        edges.add(((e, d), (d, fq)))
                    else:
                        minslack = best if minslack is None else min(minslack, best)
        keep = {(e, d) for e in S for d in S}
        while True:
            outs = {u for (u, v) in edges if u in keep and v in keep}
            ins_ = {v for (u, v) in edges if u in keep and v in keep}
            new = keep & outs & ins_
            if new == keep:
                break
            keep = new
        if not keep:
            return "CERTIFIED (no infinite bad path), smallest slack %.3g, cut down %s" % (float(minslack), cutdown(minslack))
        kept = {(u, v) for (u, v) in edges if u in keep and v in keep}
        od = {}
        for (u, v) in kept:
            od[u] = od.get(u, 0) + 1
        if all(c == 1 for c in od.values()):
            return "CERTIFIED (eventually periodic: %s), smallest slack %.3g, cut down %s" % (sorted(keep), float(minslack), cutdown(minslack))
        newS = {d for (e, d) in keep}
        if newS == S:
            return "not certified: digits %s" % sorted(S)
        S = newS
    return "no convergence"


LMAX, mo = int(sys.argv[1]), int(sys.argv[2])
r = F(int(sys.argv[3]), int(sys.argv[4]))
p, pp = int(sys.argv[5]), int(sys.argv[6])
print("LMAX=%d m=%d r=%s {%d,%d}: %s" % (LMAX, mo, r, p, pp, certify(p, pp, mo, r, LMAX)))
