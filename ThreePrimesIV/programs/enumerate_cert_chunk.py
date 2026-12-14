"""Independent re-implementation of the enumeration of the pairs of levels with 1 < u <= 99, 5 <= b < 10^1000, in integer arithmetic only:
certified continued fractions (as certify_cf.py), for every n and every y in -4..4 ALL integers x with q_n <= b = x q_n + y q_{n+1} < q_{n+1} (no pruning by delta), a = x p_n + y p_{n+1},
decision 0 < b^2 ln p' - a^2 ln p <= ln 99 by integer enclosures (as verify_members.py).  Compares the set with the list FILE (p pp a b u).  Usage: enumerate_cert.py FILE"""
# CHUNK VERSION (enumerate_cert_chunk.py ORIENTATION [FILE]): ORIENTATION = 0..5 selects one ordered pair (p, pp) of the six; writes the pairs found to pairs_<p>_<pp>.txt (sorted, one line p pp a b)
# and prints the counts and the SHA-256 of that file.  If FILE (the list p pp a b u) is given, the pairs of that orientation are compared with it.
import sys, time
from fractions import Fraction
from math import isqrt
t0 = time.time()
S = 10 ** 2600
def atanh_inv(k):
    t = S // k; tot = t; i = 0; k2 = k * k; err = 1
    while t > 0:
        i += 1
        t //= k2; err += 2
        tot += t // (2 * i + 1); err += 1
    return tot, err + 3
a3, e3 = atanh_inv(3); a5, e5 = atanh_inv(5); a9, e9 = atanh_inv(9); a21, e21 = atanh_inv(21)
ln2 = 2 * a3; e2 = 2 * e3
ln3 = ln2 + 2 * a5; e_3 = e2 + 2 * e5
ln5 = 2 * ln2 + 2 * a9; e_5 = 2 * e2 + 2 * e9
ln11 = ln2 + ln5 + 2 * a21; e_11 = e2 + e_5 + 2 * e21
EL = 4 * max(e2, e_3, e_5, e_11)
LN = {2: ln2, 3: ln3, 5: ln5}
LN99_lo = 2 * ln3 + ln11 - 3 * EL      # certified lower bound of ln 99
LN99_hi = 2 * ln3 + ln11 + 3 * EL
BMAX = 10 ** 1000
found = set(); uncertified = []; cand = 0
import hashlib
ORI = [(p_, q_) for p_ in (2, 3, 5) for q_ in (2, 3, 5) if p_ != q_]
ONE = ORI[int(sys.argv[1])]
for p in (2, 3, 5):
    for pp in (2, 3, 5):
        if p == pp: continue
        if (p, pp) != ONE: continue
        A_lo, A_hi = LN[pp] - EL, LN[pp] + EL
        B_lo, B_hi = LN[p] - EL, LN[p] + EL
        lo = Fraction(isqrt(A_lo * S * S // B_hi), S)
        hi = Fraction(isqrt((A_hi * S * S + B_lo - 1) // B_lo) + 1, S)
        cs = [(1, 0)]                      # (p_{-1}, q_{-1}) ; then (p_0, q_0), ...
        pm, qm, pn, qn = 1, 0, None, None
        quots = []
        while True:
            a = lo.numerator // lo.denominator
            assert hi.numerator // hi.denominator == a, 'quotient not certified'
            quots.append(a)
            if pn is None: pm, qm, pn, qn = 1, 0, a, 1
            else: pm, qm, pn, qn = pn, qn, a * pn + pm, a * qn + qm
            cs.append((pn, qn))
            if qn > 10 ** 1002: break
            lo, hi = 1 / (hi - a), 1 / (lo - a)
        # cs[k+1] = (p_k, q_k)
        for k in range(1, len(cs) - 1):
            (pa, qa), (pb, qb) = cs[k], cs[k + 1]
            if qa >= BMAX: break
            for y in range(-4, 5):
                xlo = -((y * qb - qa) // qa)
                xhi = (qb - 1 - y * qb) // qa
                for x in range(xlo, xhi + 1):
                    b = x * qa + y * qb; a_ = x * pa + y * pb
                    if b < 5 or b >= BMAX or a_ < 1: continue
                    cand += 1
                    Llo = b * b * (LN[pp] - EL) - a_ * a_ * (LN[p] + EL)
                    Lhi = b * b * (LN[pp] + EL) - a_ * a_ * (LN[p] - EL)
                    if Lhi <= 0 or Llo > LN99_hi: continue          # certainly outside
                    if Llo > 0 and Lhi <= LN99_lo: found.add((p, pp, a_, b))
                    else: uncertified.append((p, pp, a_, b))
out = sorted(found)
txt = ''.join('%d %d %d %d\n' % t for t in out)
fn = 'pairs_%d_%d.txt' % ONE
open(fn, 'w', newline='\n').write(txt)
print('orientation %d %d: candidates tested %d, pairs found %d, uncertified decisions %d, file %s sha256 %s' % (ONE + (cand, len(found), len(uncertified), fn, hashlib.sha256(txt.encode()).hexdigest())))
if len(sys.argv) > 2:
    lst = set()
    for line in open(sys.argv[2]):
        t = line.split()
        if (int(t[0]), int(t[1])) == ONE: lst.add((int(t[0]), int(t[1]), int(t[2]), int(t[3])))
    print('list: %d pairs of this orientation, equal: %s' % (len(lst), found == lst))
