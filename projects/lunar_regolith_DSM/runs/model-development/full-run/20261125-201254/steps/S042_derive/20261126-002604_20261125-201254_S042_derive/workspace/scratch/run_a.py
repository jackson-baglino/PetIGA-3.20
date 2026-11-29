import sys, time
sys.path.insert(0, 'scratch')
import check
for name in ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7']:
    t0 = time.time()
    getattr(check, name)()
    print("   (%s %.1fs)" % (name, time.time() - t0))
    sys.stdout.flush()
