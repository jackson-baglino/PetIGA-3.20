import sys
sys.path.insert(0, 'scratch')
import check
for w in ['check_s12', 'check_units']:
    print('==', w)
    getattr(check, w)()
