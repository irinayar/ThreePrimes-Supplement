"""Claude: floating graph elimination (cf_elim_graph.run, LMAX = 2) at a fixed radius for m in a range, with timing.
Usage: python scan_m.py r m_from m_to"""
import sys, importlib.util, io, contextlib, time
r, m0, m1 = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
spec = importlib.util.spec_from_file_location("cg", "cf_elim_graph.py")
sys.argv = ["cf_elim_graph.py", "2", "1", "0.2"]
with contextlib.redirect_stdout(io.StringIO()):
    cg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cg)
t0 = time.time()
for m in range(m0, m1 + 1):
    if (m + r) / (1 - r) >= (1 - r) / r:
        break
    t = time.time()
    res = " | ".join("{%d,%d} " % pq + cg.run(pq[0], pq[1], m, r, 2)[:30] for pq in ((2, 5), (3, 5)))
    print("m=%d {2,3}: %s  [%.1f s]" % (m, res[:60], time.time() - t), flush=True)
    if time.time() - t0 > 240:
        print("time cap")
        break
