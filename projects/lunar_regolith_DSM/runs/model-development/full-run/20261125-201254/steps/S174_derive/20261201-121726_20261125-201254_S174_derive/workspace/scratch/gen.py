import sympy as sp

def flux(f, grain_only):
    gx, gy, gz = ["Derivative(pore_mask(x, y, z), %s)" % v for v in "xyz"]
    dx, dy, dz = ["Derivative(%s, %s)" % (f, v) for v in "xyz"]
    gd = f"({gx}*{dx} + {gy}*{dy} + {gz}*{dz})"
    den = f"({gx}**2 + {gy}**2 + {gz}**2 + delta_a**2/W**2)"
    out = []
    for g, d in ((gx, dx), (gy, dy), (gz, dz)):
        pg = f"{g}*{gd}/{den}"
        gr = f"(1 - S_g(x, y, z))*({pg} + epsilon_d*({d} - {pg}))"
        out.append(f"W**2*({gr})" if grain_only else f"W**2*(S_g(x, y, z)*{d} + {gr})")
    return out

phi = "phi(x, y, z, t)"
TK, rv = "T_K(x, y, z, t)", "rho_v(x, y, z, t)"
Fx, Fy, Fz = flux(phi, False)
R_phi = (f"w_wt(x, y, z)*tau_phi({TK}, {rv})*(Derivative({phi}, t) + G_lim({TK}, {rv}, Derivative({phi}, t)))"
         f" + S_g(x, y, z)*2*{phi}*(1 - {phi})*(1 - 2*{phi})"
         f" - S_g(x, y, z)*lambda_c({TK})*c_g*{phi}**2*(1 - {phi})**2*U_s({TK}, {rv})"
         f" - 2**(1/2)*W*cos_theta*{phi}*(1 - {phi})*(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2"
         f" + Derivative(pore_mask(x, y, z), z)**2 + S_g(x, y, z)**2*delta_a**2/W**2)**(1/2)"
         f" - Derivative({Fx}, x) - Derivative({Fy}, y) - Derivative({Fz}, z)")
p0 = "phi_0(x, y, z)"
Gx, Gy, Gz = flux(p0, True)
R_init = f"Derivative({Gx}, x) + Derivative({Gy}, y) + Derivative({Gz}, z)"
res = f"({R_phi}, {R_init})"
names = ["x", "y", "z", "t", "Derivative", "phi", "pore_mask", "S_g", "w_wt", "tau_phi", "G_lim", "lambda_c", "U_s",
         "T_K", "rho_v", "c_g", "cos_theta", "W", "delta_a", "epsilon_d", "phi_0"]
ns = {n: sp.Symbol(n) for n in ["x", "y", "z", "t", "c_g", "cos_theta", "W", "delta_a", "epsilon_d"]}
for n in ["phi", "pore_mask", "S_g", "w_wt", "tau_phi", "G_lim", "lambda_c", "U_s", "T_K", "rho_v", "phi_0"]:
    ns[n] = sp.Function(n)
ns["Derivative"] = sp.Derivative
e = sp.Tuple(*sp.sympify(res, locals=ns))
print("parsed tuple of", len(e))
used = sorted({str(s) for s in e.free_symbols} | {type(f).__name__ for f in e.atoms(sp.core.function.AppliedUndef)})
print("names used:", used, "all declared:", set(used) <= set(names))
# no-grain reduction: pore_mask = 1 -> grad = 0, S_g = 1
pm = sp.Function("pore_mask")
e0 = e[0].replace(lambda a: isinstance(a, sp.Derivative) and a.expr.func == pm, lambda a: 0)
e0 = e0.subs(sp.Function("S_g")(ns["x"], ns["y"], ns["z"]), 1)
print("no-grain R_phi:", sp.simplify(e0.doit()))
open("scratch/result.txt", "w").write(res)
print(len(res))
