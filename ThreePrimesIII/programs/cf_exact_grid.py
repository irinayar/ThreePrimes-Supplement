"""Claude: exact certification (cf_elim_exact.certify) on the grids of radii r = k/1000 used in 3.15 for m = 1..5."""
import importlib.util, sys
from fractions import Fraction as F
spec = importlib.util.spec_from_file_location("cx", "cf_elim_exact.py")
sys.argv = ["cf_elim_exact.py", "1", "1", "5"]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    cx = importlib.util.module_from_spec(spec); spec.loader.exec_module(cx)
limits = {1: 214, 2: 84, 3: 64, 4: 38, 5: 24}
for m, kmax in limits.items():
    fails = []
    for k in range(1, kmax + 1):
        r = F(k, 1000)
        ok = False
        for p, pp in ((2, 3), (2, 5), (3, 5)):
            S, info = cx.certify(p, pp, m, r)
            if S is not None and len(S) <= 1:
                ok = True
                break
        if not ok:
            fails.append(k)
    print("m=%d: grid r = k/1000, k = 1..%d: exact certificate fails for k in %s" % (m, kmax, fails if fails else "none"))
