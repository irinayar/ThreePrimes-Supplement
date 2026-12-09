"""Claude: scan the widened (five-term window) elimination over m at a fixed radius, LMAX = 2, with a time cap.
Usage: python scan_wide.py r m_from m_to p pp"""
import sys, time, importlib.util, io, contextlib
r, m0, m1, p, pp = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
spec = importlib.util.spec_from_file_location("cw", "cf_graph_wide.py")
cw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cw)
t0 = time.time()
for m in range(m0, m1 + 1):
    t = time.time()
    try:
        res = cw.wide(p, pp, m, r, 2)
    except Exception as ex:
        res = "error %s" % ex
    print("m=%d {%d,%d}: %s [%.1f s]" % (m, p, pp, res[:90], time.time() - t), flush=True)
    if time.time() - t0 > 270:
        print("time cap")
        break
