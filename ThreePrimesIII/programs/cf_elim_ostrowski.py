"""Claude: elimination with Ostrowski-type candidates b = m q_k + l q_(k-1) (1 <= l <= LMAX, 0 <= m <= l*(d+1)), for which
b|b beta - a| = (m + l x)|m - l alpha| / (alpha + x), alpha = d + y (from q_(k-1) beta - p_(k-1) = -alpha (q_k beta - p_k)).
The function is a ratio of linear functions in x and in y separately, hence monotone in each on the ranges (when m - l alpha
keeps its sign), so its range is between the values at the four corners.  Floating point exploration.
Usage: python cf_elim_ostrowski.py LMAX m_orders r [r ...]"""
import sys, math

EPS = 1e-6
pairs = ((2, 3), (2, 5), (3, 5))


def good_merged(Lt, Ut):
    ivs, k = [], 1
    while True:
        ivs.append(((Lt + EPS) / k / k, (Ut - EPS) / k / k))
        if k > 1 and ((k + 1) / k) ** 2 < (Ut - EPS) / (Lt + EPS):
            ivs.append((0.0, (Ut - EPS) / k / k))
            break
        k += 1
        if k > 20000:
            break
    merged = []
    for a, b in sorted(ivs):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return merged


def inside(lo, hi, merged):
    return any(a < lo and hi < b for a, b in merged)


def eliminate(p, pp, Lt, Ut, LMAX):
    C = 2 * math.sqrt(math.log(p) * math.log(pp))
    merged = good_merged(Lt, Ut)
    T = merged[0][1] if merged[0][0] == 0.0 else 0.0
    if T <= 0:
        return None
    D0 = math.floor(C / T) + 1
    if D0 > 400:
        return None
    S = set(range(1, D0 + 1))
    while True:
        s1, s2 = min(S), max(S)
        xl, xh = 0.0, 1.0
        for _ in range(100):
            xl, xh = 1 / (s2 + xh), 1 / (s1 + xl)
        newS = set()
        for d in S:
            ok = inside(C / (d + 2 * xh), C / (d + 2 * xl), merged)
            for l in range(1, LMAX + 1):
                if ok:
                    break
                for m in range(0, l * (d + 1) + 1):
                    if math.gcd(m, l) != 1 and not (m == 0 and l == 1):
                        continue
                    s_lo, s_hi = m - l * (d + xh), m - l * (d + xl)
                    if s_lo < 0 < s_hi or s_lo == 0 or s_hi == 0:
                        continue
                    vals = []
                    for x in (xl, xh):
                        for y in (xl, xh):
                            al = d + y
                            vals.append((m + l * x) * abs(m - l * al) / (al + x))
                    lo, hi = min(vals), max(vals)
                    if lo > 0 and inside(C * lo, C * hi, merged):
                        ok = True
                        break
            if not ok:
                newS.add(d)
        if newS == S or len(newS) <= 1:
            return sorted(newS)
        S = newS


LMAX = int(sys.argv[1])
mo = int(sys.argv[2])
for rs in sys.argv[3:]:
    r = float(rs)
    Lt, Ut = math.log((mo + r) / (1 - r)), math.log((1 - r) / r)
    print("LMAX=%d orders m=%d r=%s: %s" % (LMAX, mo, rs, "; ".join("{%d,%d}: %s" % (p, pp, eliminate(p, pp, Lt, Ut, LMAX)) for p, pp in pairs)))
