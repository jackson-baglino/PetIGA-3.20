import sys
sys.path.insert(0, 'scratch')
from grep import run
run(['G_g', 'm_ra', 'M_ra', '3.3612', '3.7532', 'R6', 'C_g', 'rho_a'], ['S042', 'S043'], show_re=True)
print('#################### S071/S078/S085 C_g, e_t, R_e, R_m')
run(['C_g', 'R_e', 'R_m', 'L_sub', 'H_g'], ['S071', 'S078', 'S085'], show_re=False)
