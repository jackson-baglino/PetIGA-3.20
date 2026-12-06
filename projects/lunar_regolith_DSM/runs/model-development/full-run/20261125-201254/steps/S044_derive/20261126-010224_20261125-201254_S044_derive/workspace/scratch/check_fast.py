import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
for fn in [check.check_s1, check.check_s2, check.check_s3, check.check_s4, check.check_s5, check.check_s8, check.check_s9, check.check_result]:
    fn()
    sys.stdout.flush()
