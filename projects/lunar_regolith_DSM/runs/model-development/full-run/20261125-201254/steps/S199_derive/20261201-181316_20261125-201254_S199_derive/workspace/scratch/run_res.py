import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import check
check.build_result()
check.check_result()
print(open(os.path.join(os.path.dirname(__file__), 'result_expr.txt')).read())
