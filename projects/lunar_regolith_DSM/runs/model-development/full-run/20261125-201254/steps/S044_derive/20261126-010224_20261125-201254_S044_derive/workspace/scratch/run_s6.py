import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "s6_out.txt"), "w")
import check
check.check_s6()
