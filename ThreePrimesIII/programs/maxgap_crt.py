"""Claude: maximum cyclic gap G of the joint residue set R modulo Q = prod p^(h_p^2) (r = 1/5, targets (1,0,0), strict),
built by the Chinese remainder theorem from the three one-base residue sets; exponent log G / log Q.
Usage: python maxgap_crt.py maxN   (skips depth triples with more than maxN joint residues)"""
import sys, math, itertools

maxN = int(float(sys.argv[1]))
base = {2: 1, 3: 0, 5: 0}


def one(p, h):
    q = p ** (h * h)
    t = base[p]
    res = []
    for x in range(q):
        ok = True
        for j in range(1, h + 1):
            m = p ** (j * j)
            v = (x - t) % m
            if 5 * min(v, m - v) >= m:
                ok = False
                break
        if ok:
            res.append(x)
    return q, res


cache = {}
rows = []
for h2, h3, h5 in itertools.product(range(1, 5), range(1, 4), range(1, 3)):
    Q = 2 ** (h2 * h2) * 3 ** (h3 * h3) * 5 ** (h5 * h5)
    parts = []
    for p, h in ((2, h2), (3, h3), (5, h5)):
        if (p, h) not in cache:
            if p ** (h * h) > 3 * 10 ** 7:
                cache[(p, h)] = None
            else:
                cache[(p, h)] = one(p, h)
        parts.append(cache[(p, h)])
    if any(x is None for x in parts):
        continue
    N = len(parts[0][1]) * len(parts[1][1]) * len(parts[2][1])
    if N > maxN:
        rows.append(((h2, h3, h5), Q, N, None))
        continue
    # CRT: x = a mod q1, b mod q2, c mod q3
    (q1, r1), (q2, r2), (q3, r3) = parts
    e1 = (Q // q1) * pow(Q // q1, -1, q1)
    e2 = (Q // q2) * pow(Q // q2, -1, q2)
    e3 = (Q // q3) * pow(Q // q3, -1, q3)
    R = sorted((a * e1 + b * e2 + c * e3) % Q for a in r1 for b in r2 for c in r3)
    G = max(max(R[i + 1] - R[i] for i in range(len(R) - 1)) if len(R) > 1 else 0, Q + R[0] - R[-1])
    rows.append(((h2, h3, h5), Q, N, G))
for h, Q, N, G in sorted(rows, key=lambda t: t[1]):
    if G is None:
        print("%s Q=%d N=%d (skipped)" % (h, Q, N))
    else:
        print("%s Q=%d N=%d G=%d  log G/log Q=%.4f  G/Q^(1/3)=%.3f  (1-2r)max q_p=%.1f" % (
            h, Q, N, G, math.log(G) / math.log(Q), G / Q ** (1 / 3), 0.6 * max(2 ** (h[0] ** 2), 3 ** (h[1] ** 2), 5 ** (h[2] ** 2))))
