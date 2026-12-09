"""Claude, Tuesday 2026-12-08 (Phoenix): window elimination with growing windows, built by PATH EXTENSION.

Same test as cf_elim_graph.py / cf_graph_wide.py (functions good_merged, inside, triple_good, prune copied unchanged
from cf_elim_graph.py of the earlier two-stage elimination programs).  New here:
  * windows of length n = a + 1 + b around the centre digit d = a_(k+1): left context (e, e2, ..., e_a) gives
    x = q_(k-1)/q_k = [0; e, e2, ..., e_a + t], right context (f, ..., f_b) gives y = [0; f, ..., f_b + t],
    with the tail t in the global range [Xl, Xh] of [0; digits in S];
  * stage n is built only from the kept bad windows of stage n-1 (a window that is good for coarser ranges is good
    for finer ones, so a bad n-window has bad (n-1)-subwindows), instead of the product S^n of cf_graph_wide.py;
  * stages alternate: right context grows, then left context.
Vertices of stage n are the (n-1)-prefixes, edges prefix -> suffix for bad windows; prune to vertices on infinite
paths; empty -> success; out-degree 1 everywhere -> eventually periodic -> success (Gelfond-Schneider).
Floating point exploration only.  Usage: python cf_window_stages.py LMAX m r p pp NMAX TIMECAP_S"""
import sys, math, time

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
    keep = set(verts)
    while True:
        out_ok = {u for (u, v) in edges if u in keep and v in keep}
        in_ok = {v for (u, v) in edges if u in keep and v in keep}
        new = keep & out_ok & in_ok
        if new == keep:
            return keep
        keep = new


def tail_range(S):
    s1, s2 = min(S), max(S)
    Xl, Xh = 0.0, 1.0
    for _ in range(200):
        Xl, Xh = 1 / (s2 + Xh), 1 / (s1 + Xl)
    return Xl, Xh


def cf_range(ctx, Xl, Xh):
    """range of [0; ctx[0], ctx[1], ..., ctx[-1] + t], t in [Xl, Xh] (monotone in t)."""
    vals = []
    for t in (Xl, Xh):
        v = t
        for c in reversed(ctx):
            v = 1 / (c + v)
        vals.append(v)
    return min(vals), max(vals)


def verdict(edges):
    verts = {u for (u, v) in edges} | {v for (u, v) in edges}
    keep = prune(edges, verts)
    if not keep:
        return 'empty', keep, set()
    ke = {(u, v) for (u, v) in edges if u in keep and v in keep}
    out = {}
    for (u, v) in ke:
        out[u] = out.get(u, 0) + 1
    if all(c == 1 for c in out.values()):
        return 'cycles', keep, ke
    return 'stuck', keep, ke


def run(p, pp, mo, r, LMAX, NMAX, cap):
    t0 = time.time()
    C = 2 * math.sqrt(math.log(p) * math.log(pp))
    Lt, Ut = math.log((mo + r) / (1 - r)), math.log((1 - r) / r)
    merged = good_merged(Lt, Ut)
    T = merged[0][1] if merged[0][0] == 0.0 else 0.0
    D0 = math.floor(C / T) + 1
    S = set(range(1, D0 + 1))
    # stage 3, iterated on the digit set exactly as cf_elim_graph.py
    for it in range(40):
        Xl, Xh = tail_range(S)
        rng = {e: cf_range([e], Xl, Xh) for e in S}
        edges = {((e, d), (d, f)) for e in S for d in S for f in S
                 if not triple_good(C, merged, d, rng[e], rng[f], LMAX)}
        st, keep, ke = verdict(edges)
        if st != 'stuck':
            return 'stage 3: %s (D0=%d)' % (st, D0)
        newS = {d for (e, d) in keep}
        if newS == S:
            break
        S = newS
    print('  stage 3 stuck: D0=%d, digits %s, %d vertices, %d edges, %.1f s' % (D0, sorted(S), len(keep), len(ke), time.time() - t0), flush=True)
    a, b = 1, 1   # window = (left context of length a, centre, right context of length b), stored left-to-right
    for n in range(4, NMAX + 1):
        Xl, Xh = tail_range(S)
        # extend every kept edge u->v (windows of length n-1 = u + last of v) by one digit
        prev = {u + (v[-1],) for (u, v) in ke}
        succ = {}
        for w in prev:
            succ.setdefault(w[:-1], []).append(w)
        grow_right = (b <= a)
        if grow_right:
            b += 1
        else:
            a += 1
        windows = set()
        for w in prev:
            for w2 in succ.get(w[1:], []):
                windows.add(w + (w2[-1],))
        edges = set()
        for w in windows:
            left = list(reversed(w[:a]))   # e = w[a-1], e2 = w[a-2], ...
            d = w[a]
            right = list(w[a + 1:])
            if not triple_good(C, merged, d, cf_range(left, Xl, Xh), cf_range(right, Xl, Xh), LMAX):
                edges.add((w[:-1], w[1:]))
            if time.time() - t0 > cap:
                return 'time cap at stage %d (%d windows)' % (n, len(windows))
        st, keep, ke = verdict(edges)
        digs = sorted({x for u in keep for x in u})
        print('  stage %d (a=%d,b=%d): %d windows, %d bad, %s, digits %s, %d vertices, %.1f s' % (
            n, a, b, len(windows), len(edges), st, digs, len(keep), time.time() - t0), flush=True)
        if st != 'stuck':
            return 'stage %d: %s %s' % (n, st, sorted(keep)[:12])
        S = set(digs)
    return 'stuck at stage %d' % NMAX


if __name__ == '__main__':
    LMAX, mo, r, p, pp, NMAX, cap = (int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]),
                                     int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]))
    print('LMAX=%d m=%d r=%s {%d,%d}: %s' % (LMAX, mo, r, p, pp, run(p, pp, mo, r, LMAX, NMAX, cap)), flush=True)
