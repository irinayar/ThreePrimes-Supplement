from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec = 5200
b = (Decimal(3).ln() / Decimal(2).ln()).sqrt(); rad = F(1, 10 ** 5195); v = F(b)
def cf(x):
    o = []; n, d = x.numerator, x.denominator
    while d: a = n // d; o.append(a); n, d = d, n - a * d
    return o
c1, c2 = cf(v - rad), cf(v + rad); n = 0
while c1[n] == c2[n]: n += 1
d1 = c1[:n - 1]
d2 = list(map(int, open('dg_int.txt').read().split()))
m = min(len(d1), len(d2))
print('decimal-based:', len(d1), ' integer-based:', len(d2), ' common prefix equal:', d1[:m] == d2[:m])
