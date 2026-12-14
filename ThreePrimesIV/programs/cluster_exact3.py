"""All-order cluster check (unshifted closed zones), r = 1/m.  For every level q = p^(a^2) with ln q <= LMAX (anchor), take the levels q' in [q, W q];
normalised dead zones of the level with ratio u = q'/q: [u(mj+1), u(mj+m-1)], j >= 0, all with left end below mC; merge closed intervals; score = end/start of every
component whose start lies in [1, m) and which does not reach the cutoff mC.  Singletons (no other level in [q, Wq]) have the score m-1.
Decimal arithmetic (60 digits), not interval arithmetic.  Usage: cluster_exact2.py m W C LMAX"""
import sys, bisect, math
from decimal import Decimal as D, getcontext
getcontext().prec = 60
m = int(sys.argv[1]); W = int(sys.argv[2]); C = int(sys.argv[3]); LMAX = float(sys.argv[4])
ln = {p: D(p).ln() for p in (2, 3, 5)}
levels = []
for p in (2, 3, 5):
    a = 1
    while a * a * float(ln[p]) <= LMAX + 400:
        levels.append((a * a * ln[p], p, a)); a += 1
levels.sort(key=lambda t: t[0])
fl = [float(t[0]) for t in levels]
lnW = math.log(W) + 1e-3
anchors = [i for i in range(len(levels)) if fl[i] <= LMAX]
print('anchors', len(anchors), 'levels', len(levels), flush=True)

def comps(us):
    iv = []
    for u in us:
        j = 0
        while True:
            s = u * (m * j + 1)
            if s >= m * C: break
            iv.append((s, u * (m * j + m - 1))); j += 1
    iv.sort()
    out = []; cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce:
            if e > ce: ce = e
        else:
            out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce))
    return out

res = []; ncomp = 0; cut = 0; sizes = {}
for i in anchors:
    hi = bisect.bisect_right(fl, fl[i] + lnW)
    nb = [j for j in range(i, hi) if (levels[j][0] - levels[i][0]) <= D(W).ln() + D('0.001')]
    sizes[len(nb)] = sizes.get(len(nb), 0) + 1
    if len(nb) == 1:
        res.append((D(m - 1), i)); ncomp += 1; continue
    us = [(levels[j][0] - levels[i][0]).exp() for j in nb]
    best = D(0)
    for s, e in comps(us):
        if 1 <= s < m:
            ncomp += 1
            if e >= m * C: cut += 1; continue
            sc = e / s
            if sc > best: best = sc
    res.append((best, i))
print('neighbourhood sizes', dict(sorted(sizes.items())), 'components', ncomp, 'cut', cut)
big = sorted((r for r in res if levels[r[1]][0] > D(16).ln() * 0 + D(16).ln() * 0 + (D(16).ln())), key=lambda t: -t[0])
tiny = [(float(b), '%d^(%d^2)' % (levels[i][1], levels[i][2])) for b, i in sorted(res, key=lambda t: t[1])[:6]]
print('scores of the first six anchors:', tiny)
print('top scores for anchors q > 16:')
seen = 0
for b, i in big[:12]:
    print('   %.12f   anchor %d^(%d^2)  (ln q = %.1f)' % (float(b), levels[i][1], levels[i][2], fl[i]))
print('number of anchors with score > m-1:', sum(1 for b, i in res if b > m - 1))
with open('clus_dump_%d.txt' % m, 'w') as f:
    for b, i in res:
        if b != m - 1:
            f.write('%d %d %s\n' % (levels[i][1], levels[i][2], str(b)[:30]))
