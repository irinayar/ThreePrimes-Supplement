"""Claude: exact rational version of the elimination (cf_elim.py), with outward rounding, to certify table rows.
Logarithms: 60-digit Decimal values enclosed in intervals of radius 1e-50 (Decimal ln is correctly rounded to 60 digits).
All other steps in Fraction arithmetic; ranges of x, y rounded outward to the grid 1e-30.
Usage: python cf_elim_exact.py m r_num r_den [pairs...]  e.g. python cf_elim_exact.py 5 1 50"""
import sys
from fractions import Fraction as F
from decimal import Decimal, getcontext

getcontext().prec = 60
RAD = F(1, 10 ** 50)
GRID = 10 ** 30
EPS = F(1, 10 ** 6)
import os
SEMI = os.environ.get("SEMI", "0") == "1"


def ln_iv(x):          # x a Fraction > 0
    d = (Decimal(x.numerator) / Decimal(x.denominator)).ln()
    v = F(d)
    return v - RAD, v + RAD


def sqrt_iv(lo, hi):   # outward enclosure of sqrt on [lo, hi], lo >= 0
    def isqrt_frac(z, up):
        n = int(z * GRID * GRID)
        import math
        s = math.isqrt(n)
        if up:
            s += 1
        return F(s, GRID)
    return isqrt_frac(lo, False), isqrt_frac(hi, True)


def down(z):
    return F(z.numerator * GRID // z.denominator, GRID)


def up(z):
    return F(-((-z.numerator * GRID) // z.denominator), GRID)


def certify(p, pp, m, r):
    lp, lpp = ln_iv(F(p)), ln_iv(F(pp))
    Clo, Chi = sqrt_iv(lp[0] * lpp[0], lp[1] * lpp[1])
    Clo, Chi = 2 * Clo, 2 * Chi
    Lt = ln_iv((m + r) / (1 - r))[1] + EPS        # upper end of L, plus margin
    Ut = ln_iv((1 - r) / r)[0] - EPS              # lower end of U, minus margin
    if Lt >= Ut:
        return None, "empty"
    ivs = []
    k = 1
    while True:
        ivs.append((Lt / (k * k), Ut / (k * k)))
        if k > 1 and F((k + 1) ** 2, k * k) <= Ut / Lt:
            ivs.append((F(0), Ut / (k * k)))
            break
        k += 1
        if k > 5000:
            return None, "no overlap"
    merged = []
    for a, b in sorted(ivs):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    T = merged[0][1]
    D0 = int(Chi / T) + 1                         # digits > D0 have C/d < T
    if D0 > 400:
        return None, "too many digits"
    S = set(range(1, D0 + 1))
    minslack = None
    while True:
        s1, s2 = min(S), max(S)
        xl, xh = F(0), F(1)
        for _ in range(60):
            nxl, nxh = down(1 / (s2 + xh)), up(1 / (s1 + xl))
            if nxl == xl and nxh == xh:
                break
            xl, xh = nxl, nxh
        newS = set()
        for d in S:
            # candidates: the convergent itself, theta = 1/(d + x + y), and the semiconvergents b = m q_k + q_(k-1),
            # 0 <= m <= d, with b|b beta - a| = (m + x)(d + y - m)/(d + y + x), increasing in x and y
            cands = [(Clo / (d + 2 * xh), Chi / (d + 2 * xl))]
            if SEMI:
                for mm in range(0, d + 1):
                    vlo = (mm + xl) * (d + xl - mm) / (d + 2 * xl)
                    vhi = (mm + xh) * (d + xh - mm) / (d + 2 * xh)
                    if vlo > 0:
                        cands.append((Clo * vlo, Chi * vhi))
            best = None
            for lo, hi in cands:
                ins = [min(lo - a, b - hi) for a, b in merged if a < lo and hi < b]
                if ins:
                    best = max(ins) if best is None else max(best, max(ins))
            if best is not None:
                minslack = best if minslack is None else min(minslack, best)
            else:
                newS.add(d)
        if newS == S or len(newS) <= 1:
            S = newS
            break
        S = newS
    return sorted(S), minslack


m = int(sys.argv[1])
r = F(int(sys.argv[2]), int(sys.argv[3]))
for p, pp in ((2, 3), (2, 5), (3, 5)):
    S, info = certify(p, pp, m, r)
    ok = S is not None and len(S) <= 1
    print("m=%d r=%s pair {%d,%d}: left %s, %s%s" % (m, r, p, pp, S, "CERTIFIED, smallest slack %.3g" % float(info) if ok and info else info,
                                                     "" if ok else "  (not certified)"))
