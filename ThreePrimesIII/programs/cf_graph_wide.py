"""Claude: widened graph elimination.  After the triple elimination of cf_elim_graph.py is stuck with digit set S,
use windows of five consecutive partial quotients (a_(k-1), a_k, a_(k+1), a_(k+2), a_(k+3)) = (e2, e, d, f, f2):
x = q_(k-1)/q_k = [0; e, e2, ...] and y = [0; f, f2, ...] get ranges refined by the second digit.
A window is bad if no candidate (convergent or b = m q_k + l q_(k-1), l <= LMAX) lands in the good set.
Vertices: 4-tuples, edges (e2,e,d,f) -> (e,d,f,f2) for bad windows; prune to infinite paths; out-degree 1 -> periodic.
Floating point exploration.  Usage: python cf_graph_wide.py LMAX m r p pp"""
import sys, math, io, contextlib, importlib.util, itertools

spec = importlib.util.spec_from_file_location("cg", "cf_elim_graph.py")
sys_argv = sys.argv
sys.argv = ["cf_elim_graph.py", "2", "1", "0.2"]
with contextlib.redirect_stdout(io.StringIO()):
    cg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cg)
sys.argv = sys_argv


def stuck_digits(p, pp, mo, r, LMAX):
    """Rerun the triple iteration and return the final digit set S and the kept pairs (or a success string)."""
    C = 2 * math.sqrt(math.log(p) * math.log(pp))
    Lt, Ut = math.log((mo + r) / (1 - r)), math.log((1 - r) / r)
    merged = cg.good_merged(Lt, Ut)
    T = merged[0][1] if merged[0][0] == 0.0 else 0.0
    D0 = math.floor(C / T) + 1
    S = set(range(1, D0 + 1))
    for it in range(30):
        rng, Xl, Xh = ranges(S)
        edges = {((e, d), (d, f)) for e in S for d in S for f in S
                 if not cg.triple_good(C, merged, d, rng[e], rng[f], LMAX)}
        keep = cg.prune(edges, {(e, d) for e in S for d in S})
        if not keep:
            return "SUCCESS", None, C, merged
        newS = {d for (e, d) in keep}
        if newS == S:
            return S, keep, C, merged
        S = newS
    return "no convergence", None, C, merged


def ranges(S):
    s1, s2 = min(S), max(S)
    Xl, Xh = 0.0, 1.0
    for _ in range(100):
        Xl, Xh = 1 / (s2 + Xh), 1 / (s1 + Xl)
    return {e: (1 / (e + Xh), 1 / (e + Xl)) for e in S}, Xl, Xh


def wide(p, pp, mo, r, LMAX):
    S, keep, C, merged = stuck_digits(p, pp, mo, r, LMAX)
    if keep is None:
        return "triples: %s" % S
    _, Xl, Xh = ranges(S)
    # x = [0; e, e2, tail], tail in [Xl, Xh]:  x = 1/(e + 1/(e2 + t))
    def r2(e, e2):
        a, b = 1 / (e + 1 / (e2 + Xl)), 1 / (e + 1 / (e2 + Xh))
        return (min(a, b), max(a, b))
    pairs = set(keep)
    edges = set()
    for e2, e, d, f, f2 in itertools.product(sorted(S), repeat=5):
        if (e2, e) not in pairs or (e, d) not in pairs or (d, f) not in pairs or (f, f2) not in pairs:
            continue
        if not cg.triple_good(C, merged, d, r2(e, e2), r2(f, f2), LMAX):
            edges.add(((e2, e, d, f), (e, d, f, f2)))
    verts = {u for (u, v) in edges} | {v for (u, v) in edges}
    k2 = cg.prune(edges, verts)
    if not k2:
        return "WIDE SUCCESS (no infinite bad path); triple stage digits %s" % sorted(S)
    ke = {(u, v) for (u, v) in edges if u in k2 and v in k2}
    out = {}
    for (u, v) in ke:
        out[u] = out.get(u, 0) + 1
    if all(c == 1 for c in out.values()):
        return "WIDE SUCCESS (cycles only) %s" % sorted(k2)
    return "wide stuck: digits %s, %d vertices, %d edges, branching at %s" % (
        sorted(S), len(k2), len(ke), sorted(u for u, c in out.items() if c > 1)[:6])


if __name__ == "__main__":
    LMAX, mo, r, p, pp = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    print("LMAX=%d m=%d r=%s {%d,%d}: %s" % (LMAX, mo, r, p, pp, wide(p, pp, mo, r, LMAX)), flush=True)
