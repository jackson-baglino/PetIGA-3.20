import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
for n in ["check_s8", "check_s10", "check_s12", "check_s13", "check_units", "check_unused"]:
    print("==", n)
    getattr(check, n)()
