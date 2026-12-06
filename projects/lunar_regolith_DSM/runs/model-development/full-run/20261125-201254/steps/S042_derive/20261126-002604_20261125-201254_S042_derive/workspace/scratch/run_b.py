import sys, time, os
sys.path.insert(0, 'scratch')
import check
names = ['check_s8', 'check_s9', 'check_s10', 'check_s11', 'check_s12', 'check_s13']
if os.path.exists('scratch/result.txt'):
    names.append('check_result')
for name in names:
    t0 = time.time()
    getattr(check, name)()
    print("   (%s %.1fs)" % (name, time.time() - t0))
    sys.stdout.flush()
