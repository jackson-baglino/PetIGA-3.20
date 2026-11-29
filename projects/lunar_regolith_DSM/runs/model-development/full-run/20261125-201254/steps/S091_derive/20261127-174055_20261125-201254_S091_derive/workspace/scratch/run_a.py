import sys
sys.path.insert(0, 'scratch')
import check
for f in [check.check_s1, check.check_s2, check.check_s3, check.check_s4, check.check_s5, check.check_s6, check.check_s7,
          check.check_result]:
    f()
    sys.stdout.flush()
