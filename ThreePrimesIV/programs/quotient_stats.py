"""Statistics of the partial quotients of sqrt(ln3/ln2), sqrt(ln5/ln2), sqrt(ln5/ln3) (file long1000a.txt.quot: quotients to the denominator 1e1000) against the Gauss-Kuzmin law.
Counts of a >= k against N log2(1 + 1/k); chi-square for the classes 1..9, >= 10; extreme-value law for the maxima; gaps between the quotients >= 100."""
import math
seq = {}
for line in open('long1000a.txt.quot'):
    t = line.split(); k = (t[0], t[1])
    if k in (('2', '3'), ('2', '5'), ('3', '5')): seq[k] = [int(x) for x in t[2:-1]][1:]
al = [x for s in seq.values() for x in s]; N = len(al)
print('quotients', {k: len(v) for k, v in seq.items()}, 'total', N)
for k in (2, 3, 5, 10, 30, 100, 300, 1000, 3000, 10000):
    o = sum(1 for x in al if x >= k); e = N * math.log2(1 + 1 / k)
    print('k=%5d observed %5d expected %8.1f z=%5.2f' % (k, o, e, (o - e) / math.sqrt(e)))
cats = list(range(1, 10)); obs = [sum(1 for x in al if x == c) for c in cats] + [sum(1 for x in al if x >= 10)]
exp = [N * math.log2(1 + 1 / (c * (c + 2))) for c in cats] + [N * math.log2(1 + 1 / 10)]
print('chi-square %.2f (9 d.f.)' % sum((o - e) ** 2 / e for o, e in zip(obs, exp)))
for k, v in seq.items():
    n = len(v); m = max(v)
    print(k, 'n', n, 'max', m, 'P(max >= observed) %.3f' % (1 - math.exp(-n * math.log2(math.e) / m)))
    pos = [i for i, x in enumerate(v) if x >= 100]; gaps = [b - a for a, b in zip(pos, pos[1:])]
    print('   quotients >= 100 at %d positions, mean gap %.1f, largest gap %d' % (len(pos), sum(gaps) / len(gaps), max(gaps)))
