import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import check
for f in [check.check_resolution, check.check_roundtrip, check.check_kinks]:
    f()
