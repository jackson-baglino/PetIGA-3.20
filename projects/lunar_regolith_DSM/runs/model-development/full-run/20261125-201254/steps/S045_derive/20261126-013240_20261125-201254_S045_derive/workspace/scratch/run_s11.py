import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
t0 = time.time()
check.check_s11()
print('elapsed', time.time() - t0)
