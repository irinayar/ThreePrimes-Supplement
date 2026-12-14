"""General-radius quantitative form (Proposition 5.8 with the size of the quotient): rho = (1-r)/r, t = ln rho, lambda = 2.67/A < t.  If a_(n+1) >= A infinitely often then K >= rho^2 exp(-(2 sqrt(lambda t) - lambda)).
Part 1: the table of the guaranteed bound for rho in (3, 4, 9, 19, 49, 99) and A in (10^3, 10^4, 10^6).
Part 2 (data): for every convergent (P,Q) of the three numbers with a_(n+1) >= 300 up to the denominators 10^1000 and every rho, g = floor(sqrt(t/L0)), u = exp(g^2 L0) < rho: the pair g(P,Q) must be in the list (u <= 99, file w1000a.txt) and rho*u >= the guaranteed value of its own L0.
Usage: check_quant_rho.py FILE"""
import sys, math
from decimal import Decimal as D, getcontext
getcontext().prec = 2400
RH = (3, 4, 9, 19, 49, 99)
print('Part 1: guaranteed bound, cut down to two decimals (lambda = 2.67/A)')
print('rho \\ A   1e3      1e4      1e6')
for rho in RH:
    t = math.log(rho); row = []
    for A in (10**3, 10**4, 10**6):
        lam = 2.67 / A; v = rho * rho * math.exp(-(2 * math.sqrt(lam * t) - lam))
        row.append('%9.2f' % (math.floor(v * 100) / 100))
    print('%4d   ' % rho, ''.join(row), '   rho^2 = %d' % (rho * rho))
F = sys.argv[1]
ln = {p: D(p).ln() for p in (2, 3, 5)}
lst = set()
for line in open(F):
    t_ = line.split(); lst.add((int(t_[0]), int(t_[1]), int(t_[2]), int(t_[3])))
BM = 10 ** 1000
res = {rho: [] for rho in RH}
for p in (2, 3, 5):
    for pp in (2, 3, 5):
        if p == pp: continue
        theta = (ln[pp] / ln[p]).sqrt()
        x = theta; a0 = int(x); frac = x - a0
        P0, Q0, P1, Q1 = 1, 0, a0, 1
        quots = [a0]; conv = [(P1, Q1)]
        while Q1 <= BM and frac != 0:
            x = 1 / frac; a = int(x); frac = x - a
            P0, Q0, P1, Q1 = P1, Q1, a * P1 + P0, a * Q1 + Q0
            quots.append(a); conv.append((P1, Q1))
        for n in range(len(conv) - 1):
            A = quots[n + 1]
            if A < 300: continue
            P, Q = conv[n]
            L0 = abs(Q * Q * ln[pp] - P * P * ln[p])
            for rho in RH:
                T = D(rho).ln()
                g = int((T / L0).sqrt().to_integral_value(rounding='ROUND_FLOOR'))
                if g < 1: continue
                val = g * g * L0
                assert val <= T
                u = float(val.exp()); L = float(L0)
                guar = rho * rho * math.exp(-(2 * math.sqrt(L * float(T)) - L)) if L < float(T) else None
                a, b = g * P, g * Q
                inl = None
                if a < BM and b < BM:
                    key = (p, pp, a, b) if n % 2 == 0 else (pp, p, b, a)
                    inl = key in lst
                res[rho].append((A, p, pp, n, g, u, rho * u, guar, inl))
print()
print('Part 2: convergents with a >= 300 (33 numbers of quotients, two orders of the bases = 66 per radius)')
for rho in RH:
    r_ = res[rho]
    ok1 = all(x[7] is None or x[6] >= x[7] - 1e-9 for x in r_)
    ok2 = all(x[8] in (True, None) for x in r_)
    best = max(r_, key=lambda x: x[6])
    worst_gap = max(rho * rho - x[6] for x in r_)
    print('rho=%2d  pairs %d  rho*u >= guaranteed: %s  all in list: %s  best rho*u = %.4f (a=%d, bases %s, g=%d, u=%.6f)  rho^2 = %d' % (rho, len(r_), ok1, ok2, best[6], best[0], (best[1], best[2]), best[4], best[5], rho * rho))
    notin = [x[:5] for x in r_ if x[8] is False][:3]
    if notin: print('   not in list:', notin)
