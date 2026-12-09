"""Claude: record maxima of the ratio 4 q'/q of two-level unions of order-0 dead zones (q < q' <= 4q consecutive in Q),
r = 1/5, levels j <= J of 2, 3, 5, in floating point (log10, absolute error about 1e-8); also counts chains of 3 or more.
Usage: python union_float.py J"""
import sys, math
J = int(sys.argv[1])
L = {2: math.log10(2), 3: math.log10(3), 5: math.log10(5)}
top = min(J * J * L[p] for p in L)
Q = sorted((j * j * L[p], p, j) for p in L for j in range(1, J + 1))
Q = [t for t in Q if t[0] <= top and t[0] > 5]
l4 = math.log10(4)
best, rec, chains3, close = 0.0, [], 0, 0
for i in range(len(Q) - 1):
    d = Q[i + 1][0] - Q[i][0]
    if abs(d - l4) < 1e-6:
        close += 1
    if d <= l4:
        if i + 2 < len(Q) and Q[i + 2][0] - Q[i + 1][0] <= l4:
            chains3 += 1
        ratio = 4 * 10 ** d
        if ratio > best:
            best = ratio
            rec.append((Q[i][0], Q[i][1], Q[i][2], Q[i + 1][1], Q[i + 1][2], ratio))
print("levels", len(Q), "up to 1e%.0f; chains of >= 3 linked: %d; pairs within 1e-6 of ratio 4 (unresolved): %d" % (top, chains3, close))
for e, p, j, p2, j2, ratio in rec:
    print("  about 1e%.0f: %d^(%d^2), %d^(%d^2): union ratio %.6f" % (e, p, j, p2, j2, ratio))
