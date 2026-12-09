"""Claude: triples of levels 2^(a^2), 3^(b^2), 5^(c^2) all within a factor R of each other (floating logs), levels up to
the smallest top level for j <= J.  Usage: python triple_clusters.py J"""
import sys, math
J = int(sys.argv[1])
L = {2: math.log(2), 3: math.log(3), 5: math.log(5)}
top = min(J * J * L[p] for p in L)
Q = sorted((j * j * L[p], p) for p in L for j in range(1, J + 1) if j * j * L[p] <= top)
for R in (4, 16, 100, 1e3, 1e4, 1e6):
    lr = math.log(R)
    cnt = 0; last = None; examples = []
    i0 = 0
    for i in range(len(Q)):
        while Q[i][0] - Q[i0][0] > lr:
            i0 += 1
        if len({p for _, p in Q[i0:i + 1]}) == 3:
            # count each maximal window once by its right end only when it newly becomes a triple window
            key = tuple(sorted(Q[i0:i + 1]))
            if last is None or Q[i0][0] > last:
                cnt += 1
                last = Q[i][0]
                if len(examples) < 3 and Q[i][0] > math.log(1e5):
                    examples.append("1e%.0f" % (Q[i][0] / math.log(10)))
    print("R=%g: triple clusters (disjoint windows) up to 1e%.0f: %d; first large ones at %s" % (R, top / math.log(10), cnt, examples))
