"""Run `python -I ARGS...` as a child process, write its stdout+stderr to OUT, and write 'elapsed seconds, peak working set MB, exit code' to OUT.res.
Usage: measure.py OUT arg1 arg2 ...   (peak working set read from the child's process handle with psapi.GetProcessMemoryInfo; Windows)"""
import sys, subprocess, time, ctypes
from ctypes import wintypes

class PMC(ctypes.Structure):
    _fields_ = [('cb', wintypes.DWORD), ('PageFaultCount', wintypes.DWORD), ('PeakWorkingSetSize', ctypes.c_size_t), ('WorkingSetSize', ctypes.c_size_t),
                ('QuotaPeakPagedPoolUsage', ctypes.c_size_t), ('QuotaPagedPoolUsage', ctypes.c_size_t), ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t),
                ('QuotaNonPagedPoolUsage', ctypes.c_size_t), ('PagefileUsage', ctypes.c_size_t), ('PeakPagefileUsage', ctypes.c_size_t)]

out = sys.argv[1]
t0 = time.time()
with open(out, 'w', encoding='utf-8', newline='\n') as f:
    p = subprocess.Popen([sys.executable, '-I'] + sys.argv[2:], stdout=f, stderr=subprocess.STDOUT)
    peak = 0
    pmc = PMC(); pmc.cb = ctypes.sizeof(PMC)
    while p.poll() is None:
        if ctypes.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(int(p._handle)), ctypes.byref(pmc), pmc.cb):
            peak = max(peak, pmc.PeakWorkingSetSize)
        time.sleep(0.2)
    if ctypes.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(int(p._handle)), ctypes.byref(pmc), pmc.cb):
        peak = max(peak, pmc.PeakWorkingSetSize)
el = time.time() - t0
open(out + '.res', 'w').write('%.1f s elapsed, peak working set %d MB, exit code %d\n' % (el, peak // (1024 * 1024), p.returncode))
