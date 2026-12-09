"""Claude: continued fractions of beta = sqrt(log p'/log p) for the pairs {2,3}, {2,5}, {3,5} and the numbers
x_k = q_k |q_k beta - p_k| of the convergents p_k/q_k.  With L1 = log 1.5/(2 sqrt(log p log p')), L2 = log 4/(2 sqrt(log p log p')),
a convergent is GOOD if x_k <= L2/4 - eta or L1 + eta <= x_k <= L2 - eta (eta = 0.001): then some multiple b = m q_k, a = m p_k
(m >= 1) gives two levels of different bases with ratio in (1.5, 4) for large q_k (see III 3.15).  Decimal arithmetic with P digits.
Usage: python cf_nine.py P"""
import sys
from decimal import Decimal, getcontext

P = int(sys.argv[1])
getcontext().prec = P + 50
eta = Decimal("0.001")
for p, pp in ((2, 3), (2, 5), (3, 5)):
    lp, lpp = Decimal(p).ln(), Decimal(pp).ln()
    beta = (lpp / lp).sqrt()
    g = (lp * lpp).sqrt()
    L1 = Decimal("1.5").ln() / (2 * g)
    L2 = Decimal(4).ln() / (2 * g)
    x = beta
    h0, h1, k0, k1 = 0, 1, 1, 0          # p_{-2}, p_{-1}, q_{-2}, q_{-1}
    good = total = 0
    bad_band = high = 0
    firstbad = []
    terms = []
    while True:
        a = int(x)
        terms.append(a)
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        if len(str(k1)) > P // 2 - 10:  # keep q_k^2 well inside the precision
            break
        xk = k1 * abs(k1 * beta - h1)
        total += 1
        if xk <= L2 / 4 - eta or (L1 + eta <= xk <= L2 - eta):
            good += 1
        elif xk > L2 - eta:
            high += 1
        else:
            bad_band += 1
        frac = x - a
        if frac == 0:
            break
        x = 1 / frac
    print("pair {%d,%d}: beta = %s...; L1 = %.4f, L2 = %.4f, bad band (%.4f, %.4f) and above %.4f" % (
        p, pp, str(beta)[:12], L1, L2, L2 / 4, L1, L2))
    print("   convergents examined %d (q_k up to about 10^%d): good %d, in the band %d, above L2 %d" % (
        total, len(str(k1)) - 1, good, bad_band, high))
    print("   first partial quotients:", terms[:25], " largest:", max(terms))
