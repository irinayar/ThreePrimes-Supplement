"""Claude: automated version of ChatGPT's continued-fraction elimination (Theorem ninerad of III 3.15).
For a pair of bases {p, p'} let beta = sqrt(log p'/log p), C = 2 sqrt(log p log p'); a convergent gives a pair of levels
with log ratio g = C theta + o(1), theta = 1/(d + x + y), d the next partial quotient, x, y in [0;...] ranges.
Target: log ratios in [Lt, Ut] (for (2-r)/r: Lt = log((1+r)/(1-r)), Ut = log((1-r)/r); for (3-r)/r: Lt = log((2+r)/(1-r))).
Good set G = union over k >= 1 of [Lt/k^2, Ut/k^2] (shrunk by a margin).  Digits whose g-range lies in G are eliminated,
the ranges of x, y are tightened, and this is repeated.  If at most one digit is left, the partial quotients are
eventually constant, beta is quadratic, log p'/log p algebraic, contradicting Gelfond-Schneider: success.
Usage: python cf_elim.py target(2 or 3) r [r ...]"""
import sys, math

MARG = 1e-6
target = int(sys.argv[1])
pairs = ((2, 3), (2, 5), (3, 5))


def good_set(Lt, Ut):
    ivs = []
    k = 1
    while True:
        lo, hi = (Lt + MARG) / k / k, (Ut - MARG) / k / k     # repaired (ChatGPT 2f21268c): margin before scaling
        ivs.append((lo, hi))
        if ((k + 1) / k) ** 2 < (Ut - MARG) / (Lt + MARG) and k > 1:
            # from k on, the images overlap: (0, hi] is covered
            ivs.append((0.0, hi))
            break
        k += 1
        if k > 10000:
            break
    return ivs


_cache = {}


def covered(lo, hi, ivs):
    # is [lo, hi] inside a single interval of the union (merged once per good set)?
    key = id(ivs)
    if key not in _cache:
        merged = []
        for a, b in sorted(ivs):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        _cache.clear()
        _cache[key] = (ivs, merged)
    merged = _cache[key][1]
    return any(a <= lo and hi <= b for a, b in merged), merged


def eliminate(p, pp, Lt, Ut):
    C = 2 * math.sqrt(math.log(p) * math.log(pp))
    ivs = good_set(Lt, Ut)
    _, merged = covered(0, 0, ivs)
    T = merged[0][1] if merged[0][0] == 0.0 else 0.0
    D0 = math.floor(C / T) + 1 if T > 0 else None
    if D0 is None or D0 > 400:
        return None, "no initial segment or too many digits"
    S = set(range(1, D0 + 1))          # digits >= D0+1 give g <= C/(D0+1) < T
    for it in range(200):
        xl, xh = 0.0, 1.0                                     # reset each round (ChatGPT's replay)
        s1, s2 = min(S), max(S)
        # fixed point for the ranges of [0; d, rest] with d in S
        for _ in range(100):
            nxl, nxh = 1 / (s2 + xh), 1 / (s1 + xl)
            if abs(nxl - xl) < 1e-15 and abs(nxh - xh) < 1e-15:
                break
            xl, xh = nxl, nxh
        newS = set()
        for d in S:
            lo, hi = C / (d + 2 * xh), C / (d + 2 * xl)
            ok, _ = covered(lo, hi, ivs)
            if not ok:
                newS.add(d)
        if newS == S:
            break
        S = newS
        if len(S) <= 1:
            break
    return sorted(S), "x in [%.4f, %.4f]" % (xl, xh)


for rs in sys.argv[2:]:
    r = float(rs)
    if target == 2:
        Lt, Ut = math.log((1 + r) / (1 - r)), math.log((1 - r) / r)
    else:
        Lt, Ut = math.log((2 + r) / (1 - r)), math.log((1 - r) / r)
    if Lt >= Ut:
        print("r=%s: empty target" % rs)
        continue
    res = []
    for p, pp in pairs:
        S, info = eliminate(p, pp, Lt, Ut)
        res.append("{%d,%d}: left %s" % (p, pp, S))
    print("target (%d-r)/r, r=%s (Lt=%.4f, Ut=%.4f): %s" % (target, rs, Lt, Ut, "; ".join(res)))
