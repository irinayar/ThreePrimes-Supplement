"""Claude, Tuesday 2026-12-08 (Phoenix): the witness-free window of TWO levels Q < uQ with the zones of ALL orders
of both levels (floating exploration).  A point x is live for a level q if |x - n q| < r q for some integer n.
Above x = rQ the first point live for both levels is X(u) = min over n, n' >= 1 with overlapping live intervals
(nQ - rQ, nQ + rQ) and (n'uQ - ruQ, n'uQ + ruQ) of max(nQ - rQ, n'uQ - ruQ)  [n' = 0 cannot overlap for n >= 1 when
ru <= 1 - r; for u >= (1-r)/r the window is the order-0 zone of Q only, R = (1-r)/r].  The window ratio is
R2(u) = X(u)/(rQ).  Usage: python -I two_level_window.py r_num r_den umax steps"""
import sys, math

rn, rd, umax, steps = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
r = rn / rd


def R2(u, nmax=100000):
    if r * u > 1 - r:
        return (1 - r) / r
    best = math.inf
    for n2 in range(1, nmax):
        c = n2 * u                       # centre of the n2-th live interval of uQ, in units of Q
        lo2 = c - r * u
        if lo2 > best:
            break
        # Q-live intervals (n - r, n + r) meeting (c - ru, c + ru): n within r + ru of c
        for n in range(max(1, math.floor(c - r - r * u)), math.ceil(c + r + r * u) + 1):
            if abs(n - c) < r + r * u:
                x = max(n - r, lo2)
                best = min(best, x)
    return best / r


S = None
best = (0, None)
rows = []
for i in range(1, steps + 1):
    u = 1 + (umax - 1) * i / steps
    R = R2(u)
    rows.append((u, R))
    if R > best[0]:
        best = (R, u)
print('r = %s/%s: sup over the grid of R2(u) for u in (1, %s]: %.6f at u = %.6f' % (rn, rd, umax, best[0], best[1]))
rows.sort(key=lambda t: -t[1])
print('top values (u, R2):', [(round(u, 5), round(R, 4)) for u, R in rows[:12]])
