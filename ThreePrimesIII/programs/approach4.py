"""Claude: how close does q'/q come to 4 from below, for q = p^(a^2) < q' = p'^(b^2) of two different bases?
log(q'/q) = log p * v with v = b^2 alpha - a^2, alpha = log p' / log p.  Only a = floor(b sqrt(alpha)) gives 0 < v < 2 b sqrt(alpha);
the order-0 zones of q, q' are linked when p^v <= 4, and the union has the ratio 4 p^v (< 16).
Exact up to the precision of alpha (60 decimal digits, integer arithmetic).  Prints the record values of p^v <= 4 for b <= N.
Usage: python approach4.py N"""
import sys
from decimal import Decimal, getcontext

getcontext().prec = 80
N = int(float(sys.argv[1]))
S = 10 ** 60
ln = {p: Decimal(p).ln() for p in (2, 3, 5)}
for p, pp in ((2, 3), (3, 2), (2, 5), (5, 2), (3, 5), (5, 3)):
    alpha = ln[pp] / ln[p]
    A = int(alpha * S)                       # alpha * 10^60, error < 1
    R = int(alpha.sqrt() * S)                # sqrt(alpha) * 10^60
    c = int(Decimal(4).ln() / ln[p] * S)     # v <= c  <=>  p^v <= 4
    best = -1
    rec = []
    for b in range(1, N + 1):
        a = (b * R) // S                     # floor(b sqrt(alpha)) (exact unless b*sqrt(alpha) is within b/10^60 of an integer)
        if a < 1:
            continue
        v = b * b * A - a * a * S            # v * 10^60, error < b^2
        if 0 < v <= c and v > best:
            best = v
            rec.append((b, a, v))
    print("q = %d^(a^2), q' = %d^(b^2), b <= %d:" % (p, pp, N))
    for b, a, v in rec[-4:]:
        ratio = Decimal(p) ** (Decimal(v) / S)
        print("    b=%d a=%d  q'/q = %.9f  union ratio 4q'/q = %.6f  (n {n beta} scale: b*(b*sqrt(alpha)-a) = %.6f)" % (
            b, a, ratio, 4 * ratio, float(Decimal(b) * (Decimal(b) * alpha.sqrt() - a))))
