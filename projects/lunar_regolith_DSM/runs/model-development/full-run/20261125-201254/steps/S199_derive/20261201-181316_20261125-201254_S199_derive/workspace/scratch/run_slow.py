import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import check
for nm in ['check_s11', 'check_s12', 'check_s13']:
    print('==', nm, flush=True)
    getattr(check, nm)()
