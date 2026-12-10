"""Claude, 2026-12-09: integer replay of the threshold D0 of always-good partial quotients (46, 55, 70 for {2,3}, {2,5}, {3,5}) at r = 1/5, m = 2."""
import math
from fractions import Fraction as F
P = 400
S = 1 << P
E = 16
def atanh_frac(a, b):
    x = (S * a) // b; a2, b2 = a * a, b * b; term, total, n = x, x, 1
    while term:
        term = (term * a2) // b2; total += term // (2 * n + 1); n += 1
    return total
L2 = 2 * atanh_frac(1, 3)
def ln_int(n):
    k = max(0, round(math.log2(n)))
    if n == 2 ** k: return k * L2
    return k * L2 + 2 * atanh_frac(abs(n - 2 ** k), n + 2 ** k) * (1 if n > 2 ** k else -1)
eps = F(1, 10 ** 6)
Lt = F(ln_int(11) - 2 * L2 + E, S) + eps       # ln(11/4) rounded up, plus the margin of the article's programs
Ut = F(2 * L2 - E, S) - eps                    # ln 4 rounded down, minus the margin
k = 1
while not (k > 1 and F((k + 1) ** 2, k * k) <= Ut / Lt):
    k += 1
T = Ut / (k * k)
print('k0 =', k, ' T =', float(T))
for p, pp in [(2, 3), (2, 5), (3, 5)]:
    LP, LPP = ln_int(p), ln_int(pp)
    Chi = F(2 * (math.isqrt((LP + E) * (LPP + E)) + 1), S)
    D0 = int(Chi / T) + 1
    print('{%d,%d}: D0 = %d, C+/D0 = %.9f < T: %s' % (p, pp, D0, float(Chi / D0), Chi / D0 < T))
