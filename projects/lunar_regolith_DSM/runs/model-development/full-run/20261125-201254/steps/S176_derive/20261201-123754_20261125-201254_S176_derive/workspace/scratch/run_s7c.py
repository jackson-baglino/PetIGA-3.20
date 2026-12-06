import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check

# check_s7c: dt convergence of the ramp-driven depression, 5 um grain (33 elements), forcing t_b = tau_phi/236
l = 5e-6
t_b = check.eps_d * check.h_m**2 / (check.delta_w * l**2) / 236.0
n_el = int(round(l / check.h_m))
res = []
for k in [50, 200, 800, 3200, 12800]:
    w, wl = check.depression_run(n_el, t_b, t_b / k)
    res.append((k, round(w, 2), round(wl, 3)))
print("5 um, t_b =", f"{t_b:.3e}", "; (t_b/dt, min depression with ramp, constant slope) in C' delta_w:", res)
