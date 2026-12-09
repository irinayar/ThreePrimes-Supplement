"""Claude: record minima of the live-interval ratio for r = 1/5 over the levels j <= J of the bases 2, 3, 5, in floating point
(logarithms; absolute error about 1e-9 in log10, enough for ratios that differ from 1 by more than 1e-6).
live ratio between a union ending with level q and the next element q': 0.2 q' / (0.8 q) = q'/(4q), counted when q' > 4q
and no further element lies in (q, 4q]... here simply for consecutive elements of Q: q'/q > 4."""
import sys, math

J = int(sys.argv[1])
L = {2: math.log10(2), 3: math.log10(3), 5: math.log10(5)}
top = min(J * J * L[p] for p in L)
Q = sorted((j * j * L[p], p, j) for p in L for j in range(1, J + 1))
Q = [t for t in Q if t[0] <= top]
best = 10.0
rec = []
for u, v in zip(Q, Q[1:]):
    # consecutive elements of Q; the live interval after a union ending at u exists when v > 4 u and no element in between: consecutive
    lr = v[0] - u[0] - math.log10(4)
    if 1e-9 < lr < 5:
        ratio = 10 ** lr
        if ratio - 1 < best - 1:
            best = ratio
            rec.append((u[0], u[1], u[2], v[1], v[2], ratio))
print("levels", len(Q), "up to 10^%.0f" % top)
for e, p, j, p2, j2, ratio in rec:
    print("  q about 1e%.0f: %d^(%d^2) -> %d^(%d^2): ratio %.6f, q'/(4q) - 1 = %.2e" % (e, p, j, p2, j2, ratio, ratio - 1))
