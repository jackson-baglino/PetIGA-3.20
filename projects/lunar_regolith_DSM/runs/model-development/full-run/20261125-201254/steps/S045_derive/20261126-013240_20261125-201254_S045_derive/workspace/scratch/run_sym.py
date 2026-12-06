import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
for n in ['check_s1', 'check_s2', 'check_s4', 'check_s5', 'check_s6', 'check_s7', 'check_s8', 'check_s10', 'check_units']:
    try:
        getattr(check, n)()
    except Exception as e:
        print(n, 'ERROR', repr(e))
