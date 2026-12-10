"""Claude, Wednesday 2026-12-09 (Phoenix): INDEPENDENT replay of the bad-block certificates (Proposition of ThreePrimesIII 3.15,
r = 1/5, m = 2, l <= LMAX): integer fixed-point logarithms from atanh series (no Decimal), integer square root for C,
Fractions only for the interval arithmetic on the box x, y in [1/(max D + 1), 1/min D].

G = union of [L/j^2, U/j^2], L = ln(11/4), U = ln 4; outward: L^- = L - 2E, U^+ = U + 2E (E = unit margin per logarithm);
pieces j = 1, 2, ... while U^+/(j+1)^2 < L^-/j^2, then [0, U^+/j^2].  For every d in D the convergent value
C/(d+x+y) and every candidate value C (m'+l x)|m'-l(d+y)|/(d+x+y), 1 <= l <= LMAX, 0 <= m' <= l(d+1), gcd(m',l) = 1,
is enclosed (num_lo*|s|_lo/den_hi, num_hi*|s|_hi/den_lo, C^-, C^+) and its distance to the enlarged G is computed.
A FAIL is printed if an enclosure meets G or the sign of s changes on the box.
Usage: python -I replay_badblock_int.py LMAX p pp d1,d2,..."""
import sys, math
from fractions import Fraction as F

LMAX, PL, PP = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
D = sorted(int(t) for t in sys.argv[4].split(','))
P = 400
S = 1 << P
E = 16


def atanh_frac(a, b):
    x = (S * a) // b
    a2, b2 = a * a, b * b
    term, total, n = x, x, 1
    while term:
        term = (term * a2) // b2
        total += term // (2 * n + 1)
        n += 1
    return total


L2 = 2 * atanh_frac(1, 3)


def ln_int(n):
    k = max(0, round(math.log2(n)))
    if n == 2 ** k:
        return k * L2
    return k * L2 + 2 * atanh_frac(abs(n - 2 ** k), n + 2 ** k) * (1 if n > 2 ** k else -1)


LP, LPP = ln_int(PL), ln_int(PP)
Lq = ln_int(11) - 2 * L2           # ln(11/4)
Uq = 2 * L2                         # ln 4
# C = 2 sqrt(ln p ln pp), enclosed
Clo = 2 * math.isqrt(((LP - E) * (LPP - E))) * 1          # sqrt of S^2-scaled product -> scaled by S
Chi = 2 * (math.isqrt((LP + E) * (LPP + E)) + 1)
Clo_f, Chi_f = F(Clo, S), F(Chi, S)
Lm = F(Lq - 2 * E, S)
Up = F(Uq + 2 * E, S)
pieces = []
j = 1
while True:
    pieces.append((Lm / (j * j), Up / (j * j)))
    if Up / ((j + 1) ** 2) >= Lm / (j * j):
        pieces.append((F(0), Up / (j * j)))
        break
    j += 1
xl, xh = F(1, max(D) + 1), F(1, min(D))
yl, yh = xl, xh


def dist(lo, hi):
    best = None
    for a, b in pieces:
        if hi >= a and lo <= b:
            return None
        dd = a - hi if hi < a else lo - b
        best = dd if best is None else min(best, dd)
    return best


worst = None
count = 0
for d in D:
    lo, hi = Clo_f / (d + xh + yh), Chi_f / (d + xl + yl)
    dd = dist(lo, hi)
    count += 1
    if dd is None:
        print('FAIL convergent d=%d' % d)
        sys.exit()
    worst = dd if worst is None else min(worst, dd)
    for l in range(1, LMAX + 1):
        for m in range(0, l * (d + 1) + 1):
            if math.gcd(m, l) != 1:
                continue
            s_lo, s_hi = m - l * (d + yh), m - l * (d + yl)
            if s_lo <= 0 <= s_hi:
                print('FAIL sign change d=%d l=%d m=%d' % (d, l, m))
                sys.exit()
            a_lo, a_hi = (s_lo, s_hi) if s_lo > 0 else (-s_hi, -s_lo)
            n_lo, n_hi = m + l * xl, m + l * xh
            vlo = Clo_f * n_lo * a_lo / (d + xh + yh)
            vhi = Chi_f * n_hi * a_hi / (d + xl + yl)
            dd = dist(vlo, vhi)
            count += 1
            if dd is None:
                print('FAIL candidate d=%d l=%d m=%d' % (d, l, m))
                sys.exit()
            worst = min(worst, dd)
n = (worst.numerator * 10 ** 12) // worst.denominator
print('PASS LMAX=%d {%d,%d} D=%s: %d values, all outside G; smallest distance cut down %d.%012d' % (LMAX, PL, PP, D, count, n // 10 ** 12, n % 10 ** 12))
