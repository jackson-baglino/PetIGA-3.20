import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import check as c
c.check_eq_rho_v()
c.check_eq_T()
c.check_eq_phi()
c.check_reduction()
