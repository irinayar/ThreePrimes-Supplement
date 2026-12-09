"""Claude: exact one-base counts and the product model for the witnesses of {2,3,5}, targets (1,0,0), r = 1/5.
For an interval [A, B) let c_p = #{k in [A, B): ||(k - t_p)/p^(j^2)|| < 1/5 for all levels j} (exact, by recursion over the
nested levels).  The bases are coprime, so by the Chinese remainder theorem the three conditions would be independent over a
full common period; the product model is (B - A) * prod_p c_p / (B - A).  The ratio actual/model measures the dependence
between the bases on [A, B).  Exact integers.  Usage: python base_product.py witnesses_list.txt"""
import sys, bisect

w = [int(x) for x in open(sys.argv[1]).read().split()]
D = int(sys.argv[2])
A_, B_ = 5, 1          # r = 1/5 = B_/A_ : condition |5x - 5mq| < q


def make(p, top):
    Q = [None]
    j = 1
    while p ** (j * j) <= top:
        Q.append(p ** (j * j))
        j += 1
    N = {0: None}
    memo = {}

    def cnt(a, b, j):
        """integers x in [a, b] with ||x / Q[i]|| < 1/5 for i = 1..j"""
        if a > b:
            return 0
        if j == 0:
            return b - a + 1
        q = Q[j]
        total = 0
        m0 = (a * D + q) // (D * q) - 1
        m1 = (b * D - q) // (D * q) + 1
        for m in range(m0, m1 + 1):
            lo = (D * m * q - q) // D + 1          # least integer x with 5x > 5mq - q
            hi = -((-(D * m * q + q)) // D) - 1    # largest integer x with 5x < 5mq + q
            lo, hi = max(lo, a), min(hi, b)
            if lo <= hi:
                total += per(lo, hi, j - 1)
        return total

    def per(lo, hi, j):
        if j == 0:
            return hi - lo + 1
        P = Q[j]
        full = (hi - lo + 1) // P
        return full * N[j] + cnt(lo + full * P, hi, j)

    for j in range(1, len(Q)):
        N[j] = cnt(0, Q[j] - 1, j)
    return lambda a, b: cnt(a, b, len(Q) - 1), Q, N


def one_base_count(p, t, A, B):
    f, Q, N = make(p, D * B + D)
    return f(A - t, B - 1 - t)


# check against brute force on a small range
def brute(p, t, A, B):
    c = 0
    for k in range(A, B):
        x = k - t
        j = 1
        ok = True
        while p ** (j * j) <= D * abs(x) + D:
            q = p ** (j * j)
            m = x % q
            if min(m, q - m) * D >= q:
                ok = False
                break
            j += 1
        c += ok
    return c


for p, t in ((2, 1), (3, 0), (5, 0)):
    for A, B in ((1, 5000), (1000, 70000), (123456, 400000)):
        assert one_base_count(p, t, A, B) == brute(p, t, A, B), (p, A, B)
print("one-base counts agree with brute force on small ranges")
print("decade: actual, product model, actual/model, and the one-base densities")
for e in range(3, int(sys.argv[3])):
    A, B = 10 ** e, 10 ** (e + 1)
    act = bisect.bisect_left(w, B) - bisect.bisect_left(w, A)
    cs = [one_base_count(p, t, A, B) for p, t in ((2, 1), (3, 0), (5, 0))]
    model = cs[0] * cs[1] * cs[2] / (B - A) ** 2
    print("[10^%d,10^%d): actual %d, model %.1f, ratio %.4f   densities %s" % (
        e, e + 1, act, model, act / model if model else 0, ["%.3e" % (c / (B - A)) for c in cs]))


print("product model summed over windows of ratio rho_w inside each decade")
for rho_w in (1.1, 1.02, 1.005):
    for e in range(5, int(sys.argv[3])):
        A, B = 10 ** e, 10 ** (e + 1)
        act = bisect.bisect_left(w, B) - bisect.bisect_left(w, A)
        model = 0.0
        a = A
        while a < B:
            b = min(B, max(a + 1, int(a * rho_w)))
            cs = [one_base_count(p, t, a, b) for p, t in ((2, 1), (3, 0), (5, 0))]
            model += cs[0] * cs[1] * cs[2] / (b - a) ** 2
            a = b
        print("  windows %.3f  [10^%d,10^%d): actual %d, model %.1f, ratio %.4f" % (rho_w, e, e + 1, act, model, act / model))
