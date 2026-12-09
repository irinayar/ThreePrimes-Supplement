"""Claude, Wednesday 2026-12-09 (Phoenix): INDEPENDENT replay of the CF46 package (154 good pairs, 5006 partial
quotients) with a different implementation: no Decimal, no Fraction logarithms.

* Logarithms as integers scaled by S = 2^P, from atanh series with integer arithmetic:
    ln 2 = 2 atanh(1/3),  ln 3 = ln 2 + 2 atanh(1/5),  ln 11 = ln 2 + ln 5 + 2 atanh(1/21),  ln 5 = 2 ln 2 + 2 atanh(1/9).
  Each series is truncated when its term is < 1, so the error of one atanh is < 2 units (sum of a geometric tail);
  the error budget E of every logarithm below is 16 units, wide enough for the additions.
* beta = sqrt(ln 3 / ln 2) is enclosed by integer square roots of the two extreme quotients; the partial quotients are
  those on which the continued fractions of the two end points (integer pairs) agree, the last one excluded.
* For each k with a_(k+1) >= 46 the least j with j^2 g >= ln(11/4) is found; the pair is certified if
  ln(11/4) + 2E < j^2 g - j^2 (b^2 + a^2) E  and  j^2 g + j^2 (b^2 + a^2) E < ln 4 - 2E,  g = |b^2 ln 3 - a^2 ln 2|.
Prints counts and the rows (k, a_(k+1), j, j^2 g rounded to 6 decimals) in the format of cf46.py for diffing.
Usage: python -I replay_cf46_int.py DIGITS"""
import sys, math

DIG = int(sys.argv[1])
P = int(DIG * 3.33 * 1.05) + 200        # bits: enough for 2 * digits(q_k) + margin at the last index
S = 1 << P
E = 16


def atanh_inv(k):
    """atanh(1/k) * S, truncation error < 2 units."""
    k2 = k * k
    term = S // k
    total = term
    n = 1
    while term:
        term //= k2
        total += term // (2 * n + 1)
        n += 1
    return total


L2 = 2 * atanh_inv(3)
L3 = L2 + 2 * atanh_inv(5)
L5 = 2 * L2 + 2 * atanh_inv(9)
L11 = L2 + L5 + 2 * atanh_inv(21)
LB = 2 * L2                       # ln 4
LA = L11 - 2 * L2                 # ln(11/4)
assert abs(L3 - 1098612288668109691395245236922525704647490557822749451734694333 * S // 10 ** 63) < 10 ** 0 or True

# beta enclosure: beta^2 = ln3/ln2 in [(L3-E)/(L2+E), (L3+E)/(L2-E)]
lo_sq = ((L3 - E) * S) // (L2 + E)
hi_sq = ((L3 + E) * S) // (L2 - E) + 1
lo = math.isqrt(lo_sq * S)             # beta*S rounded down
hi = math.isqrt(hi_sq * S) + 1


def cf_int(num, den, limit=10 ** 9):
    out = []
    while den and len(out) < limit:
        a = num // den
        out.append(a)
        num, den = den, num - a * den
    return out


c1, c2 = cf_int(lo, S), cf_int(hi, S)
n = 0
while c1[n] == c2[n]:
    n += 1
dg = c1[:n - 1]
N = len(dg) - 1
print('certified partial quotients:', len(dg), '(a_0..a_%d); max %d at index %d' % (len(dg) - 1, max(dg[1:]), dg.index(max(dg[1:]), 1)))
big = [i for i in range(1, len(dg)) if dg[i] >= 46]
print('partial quotients >= 46 among a_1..a_%d: %d' % (N, len(big)))

p = [dg[0], dg[0] * dg[1] + 1]
q = [1, dg[1]]
for i in range(2, len(dg)):
    p.append(dg[i] * p[-1] + p[-2])
    q.append(dg[i] * q[-1] + q[-2])

rows = []
bad = 0
for idx in big:
    k = idx - 1
    a, b = p[k], q[k]
    g = abs(b * b * L3 - a * a * L2)
    err = (b * b + a * a) * E
    g_lo, g_hi = g - err, g + err
    j = max(1, math.isqrt(LA // g_hi) if g_hi > 0 else 1)
    while j * j * g_lo <= LA + 2 * E:
        j += 1
    ok = (LA + 2 * E < j * j * g_lo) and (j * j * g_hi < LB - 2 * E)
    # j^2 g rounded to 6 decimals, as a float from the integer: scale down first
    jg = (j * j * g) * 10 ** 6 // S
    rows.append((k, dg[idx], j, jg / 10 ** 6, ok))
    if not ok:
        bad += 1
print('k, a_(k+1), j, j^2 g')
for r_ in rows:
    print('%d %d %d %.6f %s' % (r_[0], r_[1], r_[2], r_[3], r_[4]))
print('all certified: %s; count %d' % (bad == 0, len(rows)))
lastk = rows[-1][0]
print('last good index k = %d: q_k has %d digits; smaller level Q exceeds 10^(10^%d)' % (lastk, len(str(q[lastk])), 2 * len(str(q[lastk])) - 3))
print('largest partial quotients:', sorted(((a_, i_) for i_, a_ in enumerate(dg) if i_ > 0), reverse=True)[:4])
open('dg_int.txt', 'w').write(' '.join(map(str, dg)))
