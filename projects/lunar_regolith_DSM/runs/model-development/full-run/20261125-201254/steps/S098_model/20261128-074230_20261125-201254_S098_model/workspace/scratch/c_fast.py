import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import check
for f in [check.check_schema, check.check_names, check.check_units, check.check_values, check.check_ellst]:
    f()
