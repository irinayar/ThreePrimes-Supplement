"""Claude: pairs q = p^(a^2) < q' = p'^(b^2) of different bases with 1.5 <= q'/q <= 4.  For such a pair (r = 1/5) the order-0 zone
[0.2q', 0.8q'] covers the live window [0.8q, 1.2q] of q, so the zones of order 0 and 1 of q and the zone of order 0 of q' give a
witness-free interval [0.2q, max(1.8q, 0.8q')] of ratio >= 9 (up to the shifts by 1).  Counts such pairs with b in dyadic blocks,
for each ordered pair of bases; integer arithmetic with 60-digit logarithms.  Usage: python nine_unions.py N"""
import sys
from decimal import Decimal, getcontext

getcontext().prec = 80
N = int(float(sys.argv[1]))
S = 10 ** 60
ln = {p: Decimal(p).ln() for p in (2, 3, 5)}
tot = {}
for p, pp in ((2, 3), (3, 2), (2, 5), (5, 2), (3, 5), (5, 3)):
    alpha = ln[pp] / ln[p]
    A = int(alpha * S)
    R = int(alpha.sqrt() * S)
    lo = int(Decimal("1.5").ln() / ln[p] * S)
    hi = int(Decimal(4).ln() / ln[p] * S)
    blocks = {}
    for b in range(1, N + 1):
        a = (b * R) // S
        if a < 1:
            continue
        v = b * b * A - a * a * S
        if lo <= v <= hi:
            k = b.bit_length()
            blocks[k] = blocks.get(k, 0) + 1
    tot[(p, pp)] = blocks
    print("%d^(a^2) < %d^(b^2), 1.5 <= q'/q <= 4: counts for b in [2^(k-1), 2^k):" % (p, pp),
          " ".join("%d:%d" % (k, blocks.get(k, 0)) for k in range(1, N.bit_length() + 1)))
allb = {}
for blocks in tot.values():
    for k, c in blocks.items():
        allb[k] = allb.get(k, 0) + c
print("all six together:", " ".join("%d:%d" % (k, allb.get(k, 0)) for k in range(1, N.bit_length() + 1)))
