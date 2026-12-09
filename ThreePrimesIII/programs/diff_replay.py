import re, sys
ref, new = sys.argv[1], sys.argv[2]


def rows(fn):
    out = []
    for l in open(fn, encoding='utf-8'):
        m = re.match(r'^(\d+) (\d+) (\d+) ([\d.]+) True', l)
        if m:
            out.append((int(m.group(1)), int(m.group(2)), int(m.group(3)), float(m.group(4))))
    return out


a, b = rows(ref), rows(new)
kmax = a[-1][0]
bb = [r for r in b if r[0] <= kmax]
print('reference rows %d (k <= %d); replay rows with k <= %d: %d' % (len(a), kmax, kmax, len(bb)))
print('(k, a_(k+1), j) identical:', [r[:3] for r in a] == [r[:3] for r in bb])
print('max |j^2 g difference|: %.2e (rounding of the 6th decimal)' % max(abs(x[3] - y[3]) for x, y in zip(a, bb)))
