"""Quantitative form of Proposition 5.9 (r = 1/5, rho = 4): for a convergent (P, Q) of theta = sqrt(ln p'/ln p) with a_(n+1) >= A put L_0 = |Q^2 ln p' - P^2 ln p|, g = floor(sqrt(ln 4 / L_0)).
Then g^2 L_0 <= ln 4 < (g+1)^2 L_0, so u = exp(g^2 L_0) < 4 and ln u > ln 4 - 2 sqrt(L_0 ln 4) + L_0; K >= max(14, 4u) > 16 exp(-(2 sqrt(L_0 ln 4) - L_0)) when this exceeds 14.
Usage: check_quant59.py FILE   (FILE = list of pairs p pp a b u).  Prints, for every convergent with a_(n+1) >= 300 up to the denominators 10^1000: a_(n+1), bases, g, u, 4u, guaranteed bound, membership in the list."""
import sys, math
from decimal import Decimal as D, getcontext
getcontext().prec = 2400
F = sys.argv[1]
ln = {p: D(p).ln() for p in (2, 3, 5)}
T = D(4).ln()
lst = set()
for line in open(F):
    t = line.split()
    if 2.75 <= float(t[4]) <= 4: lst.add((int(t[0]), int(t[1]), int(t[2]), int(t[3])))
BM = 10 ** 1000
rows = []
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
            g = int((T / L0).sqrt().to_integral_value(rounding='ROUND_FLOOR'))
            val = g * g * L0
            assert val <= T < (g + 1) ** 2 * L0
            u = float(val.exp()); L = float(L0)
            guar = 16 * math.exp(-(2 * math.sqrt(L * float(T)) - L))
            a, b = g * P, g * Q
            inl = None
            if a < BM and b < BM:
                key = (p, pp, a, b) if n % 2 == 0 else (pp, p, b, a)
                inl = key in lst
            rows.append((A, p, pp, n, g, u, 4 * u, guar, inl, L))
rows.sort(reverse=True)
print('A  bases  n  g  u  4u  guaranteed 16exp(-(2sqrt(L ln4)-L))  in_list  L0')
for r in rows:
    print(r[0], (r[1], r[2]), r[3], r[4], '%.6f' % r[5], '%.4f' % r[6], '%.4f' % r[7], r[8], '%.3e' % r[9])
print('count', len(rows), ' all 4u >= guaranteed:', all(r[6] >= r[7] - 1e-9 for r in rows), ' all in list (when b<1e1000):', all(r[8] in (True, None) for r in rows), ' not in list:', [r[:5] for r in rows if r[8] is False][:5])
print('table of the guaranteed bound for a_(n+1) >= A, with L_0 <= 2.67/A:')
T_ = math.log(4)
for A in (300, 1000, 3000, 10**4, 10**5, 10**6, 10**8):
    L = 2.67 / A; v = 16 * math.exp(-(2 * math.sqrt(L * T_) - L))
    print('  A=%9d  L0<=%.3e  bound max(14, %.4f) = %.4f' % (A, L, v, max(14, v)))
