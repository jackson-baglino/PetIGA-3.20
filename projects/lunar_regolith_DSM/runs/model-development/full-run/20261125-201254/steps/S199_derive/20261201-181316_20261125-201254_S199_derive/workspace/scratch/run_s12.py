import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import check
for nm in ['check_s12', 'check_s4', 'check_units', 'build_result', 'check_result']:
    print('==', nm, flush=True)
    getattr(check, nm)()
