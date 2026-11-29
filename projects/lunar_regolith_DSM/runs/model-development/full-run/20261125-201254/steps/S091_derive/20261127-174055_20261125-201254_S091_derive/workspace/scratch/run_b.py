import sys
sys.path.insert(0, 'scratch')
import check
for f in [check.check_s8, check.check_s9, check.check_s10, check.check_s11]:
    f()
    sys.stdout.flush()
