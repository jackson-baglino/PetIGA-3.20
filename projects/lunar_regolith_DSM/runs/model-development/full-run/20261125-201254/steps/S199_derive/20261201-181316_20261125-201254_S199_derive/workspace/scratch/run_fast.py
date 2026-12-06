import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import check
for nm in ['check_s1', 'check_s3', 'check_s4', 'check_s5', 'check_s7', 'check_s8', 'check_s10', 'check_s14', 'check_units']:
    print('==', nm)
    getattr(check, nm)()
