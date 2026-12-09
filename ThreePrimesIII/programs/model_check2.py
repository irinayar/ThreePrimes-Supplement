"""Claude: independence model for the witnesses of {2,3,5}, targets (1,0,0), radius r = 1/a:
model density at k  = product over the levels (p, j) with p^(j^2) <= b|x|+b of P_q, where P_q = (number of residues m mod q
with min(m, q-m)*b < a*q) / q (exactly the levels that the test in witness_gaps.py applies).  Compares the expected number of
witnesses in each decade with the actual counts from the list.  Standard library only."""
import sys, math, bisect
from fractions import Fraction

den = int(sys.argv[1])
fn = sys.argv[2]
r = Fraction(1, den)
a, b = r.numerator, r.denominator
w = [int(x) for x in open(fn).read().split()]
base = [(2, 1), (3, 0), (5, 0)]


def P(q):
    c = sum(1 for m in range(q) if min(m, q - m) * b < a * q) if q <= 10 ** 6 else None
    if c is None:
        # count exactly: residues m with m*b < a*q, or (q-m)*b < a*q, m=0 counted once
        lo = (a * q - 1) // b + 1          # m = 0 .. lo-1 satisfy m*b < a*q
        c = min(q, 2 * lo - 1)
    return Fraction(c, q)


def dens(k):
    prod = Fraction(1)
    for p, t in base:
        x = abs(k - t)
        j = 1
        while True:
            q = p ** (j * j)
            if q > b * x + b:
                break
            if q > x:
                # x < q <= b*x+b: ||x/q|| is x/q or 1-x/q, decided by x (no randomness)
                if min(x, q - x) * b >= a * q:
                    return 0.0
            else:
                if q not in cache:
                    cache[q] = P(q)
                prod *= cache[q]
            j += 1
    return float(prod)


cache = {}


# the model density is constant between the points where a level enters; integrate it on a geometric grid
def expected(lo, hi, steps=4000):
    tot = 0.0
    ratio = (hi / lo) ** (1.0 / steps)
    x = float(lo)
    for _ in range(steps):
        y = x * ratio
        mid = int((x + y) / 2)
        tot += dens(max(mid, 1)) * (y - x)
        x = y
    return tot


for e in range(2, int(math.log10(w[-1])) + 1):
    lo, hi = 10 ** e, 10 ** (e + 1)
    act = bisect.bisect_left(w, hi) - bisect.bisect_left(w, lo)
    exp = expected(lo, hi)
    print("decade [10^%d,10^%d): actual %d, model %.1f, ratio actual/model %.3f" % (e, e + 1, act, exp, act / exp if exp else 0))
