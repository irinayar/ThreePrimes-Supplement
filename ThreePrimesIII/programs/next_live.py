"""Claude: witnesses of {2,3,5}, targets (1,0,0), r = 1/5, in [S, S + LEN) (exact integers, same test as witness_gaps.py).
Usage: python next_live.py S LEN [max_hits]"""
import sys

S, LEN = int(float(sys.argv[1])), int(float(sys.argv[2]))
MAXH = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
a, b = 1, 5
base = [(2, 1), (3, 0), (5, 0)]


def ok(k):
    for p, t in base:
        x = k - t
        j = 1
        while True:
            q = p ** (j * j)
            if q > b * abs(x) + b:
                break
            m = x % q
            if min(m, q - m) * b >= a * q:
                return False
            j += 1
    return True


def first_levels(k):
    for p, t in base:
        for j in (1, 2):
            q = p ** (j * j)
            m = (k - t) % q
            if min(m, q - m) * b >= a * q:
                return False
    return True


PERIOD = 16 * 81 * 625
res = [k for k in range(PERIOD) if first_levels(k)]
hits = []
t0 = S // PERIOD
t = t0
while PERIOD * t < S + LEN and len(hits) < MAXH:
    for rs in res:
        k = PERIOD * t + rs
        if S <= k < S + LEN and ok(k):
            hits.append(k)
    t += 1
hits.sort()
print("range [%d, %d): %d witnesses found (cap %d)" % (S, S + LEN, len(hits), MAXH))
print("first ones:", hits[:10])
if hits:
    print("first / S = %.6f" % (hits[0] / S))
