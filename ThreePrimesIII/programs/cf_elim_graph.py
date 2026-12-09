"""Claude: elimination on triples of consecutive partial quotients (e, d, f) = (a_k, a_(k+1), a_(k+2)).
x = [0; e, ...] in [1/(e + Xh), 1/(e + Xl)], y = [0; f, ...] likewise, with global ranges [Xl, Xh] of [0; digits in S].
A triple is good if the convergent or a candidate b = m q_k + l q_(k-1) (l <= LMAX) lands in the good set.
If only finitely many good k exist, the digit sequence is eventually an infinite path in the graph whose vertices are pairs
(e, d) and whose edges (e, d) -> (d, f) are the BAD triples.  We prune to the part of the graph that carries infinite paths
(vertices on or between cycles) and iterate with the new digit set.  If what is left is a single cycle (no branching), the
continued fraction is eventually periodic, beta is quadratic, contradiction (Gelfond-Schneider) -> success.
Floating point exploration.  Usage: python cf_elim_graph.py LMAX m_orders r [pairs]"""
import sys, math

EPS = 1e-6


def good_merged(Lt, Ut):
    ivs, k = [], 1
    while True:
        ivs.append(((Lt + EPS) / k / k, (Ut - EPS) / k / k))
        if k > 1 and ((k + 1) / k) ** 2 < (Ut - EPS) / (Lt + EPS):
            ivs.append((0.0, (Ut - EPS) / k / k))
            break
        k += 1
        if k > 20000:
            break
    merged = []
    for a, b in sorted(ivs):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return merged


def inside(lo, hi, merged):
    return any(a < lo and hi < b for a, b in merged)


def triple_good(C, merged, d, xr, yr, LMAX):
    (xl, xh), (yl, yh) = xr, yr
    if inside(C / (d + xh + yh), C / (d + xl + yl), merged):
        return True
    for l in range(1, LMAX + 1):
        for m in range(0, l * (d + 1) + 1):
            if math.gcd(m, l) != 1 and not (m == 0 and l == 1):
                continue
            s_lo, s_hi = m - l * (d + yh), m - l * (d + yl)
            if s_lo <= 0 <= s_hi:
                continue
            vals = [(m + l * x) * abs(m - l * (d + y)) / (d + y + x) for x in (xl, xh) for y in (yl, yh)]
            lo, hi = min(vals), max(vals)
            if lo > 0 and inside(C * lo, C * hi, merged):
                return True
    return False


def prune(edges, verts):
    # keep vertices with an in-edge and an out-edge inside the kept set, repeatedly (vertices on infinite paths)
    keep = set(verts)
    while True:
        out_ok = {u for (u, v) in edges if u in keep and v in keep}
        in_ok = {v for (u, v) in edges if u in keep and v in keep}
        new = keep & out_ok & in_ok
        if new == keep:
            return keep
        keep = new


def run(p, pp, mo, r, LMAX):
    C = 2 * math.sqrt(math.log(p) * math.log(pp))
    Lt, Ut = math.log((mo + r) / (1 - r)), math.log((1 - r) / r)
    merged = good_merged(Lt, Ut)
    T = merged[0][1] if merged[0][0] == 0.0 else 0.0
    D0 = math.floor(C / T) + 1
    if D0 > 120:
        return "too many digits (%d)" % D0
    S = set(range(1, D0 + 1))
    for it in range(30):
        s1, s2 = min(S), max(S)
        Xl, Xh = 0.0, 1.0
        for _ in range(100):
            Xl, Xh = 1 / (s2 + Xh), 1 / (s1 + Xl)
        rng = {e: (1 / (e + Xh), 1 / (e + Xl)) for e in S}
        edges = set()
        for e in S:
            for d in S:
                for f in S:
                    if not triple_good(C, merged, d, rng[e], rng[f], LMAX):
                        edges.add(((e, d), (d, f)))
        verts = {(e, d) for e in S for d in S}
        keep = prune(edges, verts)
        newS = {d for (e, d) in keep}
        if not keep:
            return "SUCCESS (no infinite bad path)"
        kept_edges = {(u, v) for (u, v) in edges if u in keep and v in keep}
        outdeg = {}
        for (u, v) in kept_edges:
            outdeg[u] = outdeg.get(u, 0) + 1
        if all(c == 1 for c in outdeg.values()):
            return "SUCCESS (only cycles without branching: eventually periodic) %s" % sorted(keep)
        if newS == S:
            return "stuck: digits %s, %d bad pairs, %d edges" % (sorted(S), len(keep), len(kept_edges))
        S = newS
    return "no convergence"


LMAX, mo, r = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
pairs = ((2, 3), (2, 5), (3, 5))
for p, pp in pairs:
    print("LMAX=%d m=%d r=%s {%d,%d}: %s" % (LMAX, mo, r, p, pp, run(p, pp, mo, r, LMAX)))
