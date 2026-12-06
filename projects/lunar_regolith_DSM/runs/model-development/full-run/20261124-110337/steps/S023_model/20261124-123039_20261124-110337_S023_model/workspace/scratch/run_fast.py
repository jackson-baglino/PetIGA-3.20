import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import check as c
for f in (c.check_schema_names, c.check_params, c.check_units, c.check_units_rhovs, c.check_rho_vs_S022,
          c.check_ranges_and_eps, c.check_contract):
    f()
