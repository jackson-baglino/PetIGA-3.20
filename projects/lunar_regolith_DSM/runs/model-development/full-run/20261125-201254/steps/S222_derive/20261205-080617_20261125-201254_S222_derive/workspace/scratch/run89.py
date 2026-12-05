import sys
sys.path.insert(0, 'scratch')
import check
for w in ['check_s8', 'check_s9']:
    print('==', w)
    getattr(check, w)()
