"""Rerun every check alone, each in a fresh interpreter, and time it."""
import subprocess, sys, time
names = ['check_s%d' % i for i in range(1, 23)] + ['check_result']
for n in names:
    t0 = time.time()
    p = subprocess.run([sys.executable, '-c', 'import sys; sys.path.insert(0, "scratch"); import check; check.%s()' % n],
                       capture_output=True, text=True)
    print('%-13s rc=%d %.1fs %s' % (n, p.returncode, time.time() - t0, (p.stdout.strip() or p.stderr.strip())[:110]))
