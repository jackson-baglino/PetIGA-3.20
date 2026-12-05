import sys
sys.path.insert(0, "scratch")
import check
for k in ["check_s2", "check_units"]:
    print("==", k); getattr(check, k)()
