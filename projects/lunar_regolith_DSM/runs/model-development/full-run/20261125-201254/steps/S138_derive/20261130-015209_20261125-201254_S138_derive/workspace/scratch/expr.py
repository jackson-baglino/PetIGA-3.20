import sympy as sp

X = "(x, y, z)"
XT = "(x, y, z, t)"
def f(n): return n + X
def g(n): return n + XT
Sg, w, cp, yc, phe, dphe, a_s = f("S_g"), f("w_wt"), f("c_p"), g("y_c"), g("phi_e"), g("dphe"), g("a_s")
phi, rv, T = g("phi"), g("rho_v"), g("T_K")
Pm = f("pore_mask")
parts = [
    f"{Sg} - Min(Max({Pm}, 0), 1)",
    f"{w} - (delta_w + (1 - delta_w)*{Sg})",
    f"{cp} - delta_w*(1 - {Sg})",
    f"{yc} - Max(Min({phi}, 1) - {Sg}, 0)",
    f"{phe} - ({phi} - {yc}**2/Max({yc} + {cp}, 1e-100))",
    f"{dphe} - (1 - {yc}*({yc} + 2*{cp})/Max(({yc} + {cp})**2, 1e-100))",
    f"{a_s} - (delta_a + (1 - delta_a)*Min(Max(1 - {phe}/{w}, 0), 1))",
    f"{g('f_ice')} - {phe}",
    f"{g('f_gas')} - (Max({Sg} - {phi}, 0) + {cp}**2/Max({yc} + {cp}, 1e-100) - Max({phi} - 1, 0))",
    f"{g('m_t')} - (rho_i*{phe} + {rv}*{w}*{a_s})",
    f"{g('C_v')} - (c_i*rho_i*{phe} + C_g*({w} - {phe}) + c_r*rho_r*(1 - {w}))",
    f"{g('e_t')} - ({g('C_v')}*({T} - T_0) + L_sub*{rv}*{w}*{a_s})",
    f"{g('k_v')} - (k_i*{phe} + k_a*({w} - {phe}) + k_r*(1 - {w}))",
]
gr = lambda q, v: f"Derivative({q}, {v})"
num = " + ".join(f"{gr(phi, v)}*({T}*{gr(rv, v)} + {rv}*{gr(T, v)})" for v in "xyz")
den = " + ".join(f"{gr(phi, v)}**2" for v in "xyz") + " + delta_a**2/W**2"
parts.append(f"{g('G_n')} - ({num})/({den})")
for v in "xyz":
    parts.append(f"{g('J_' + v)} + D_v({T})*({a_s}*({T}*{gr(rv, v)} + {rv}*{gr(T, v)}) + (1 - {a_s})*{gr(phi, v)}*{g('G_n')})/{T}")
parts.append(f"Derivative({g('m_t')}, t) + " + " + ".join(f"Derivative({Sg}*{g('J_' + v)}, {v})" for v in "xyz"))
parts.append(f"Derivative({g('e_t')}, t) - (" + " + ".join(
    f"Derivative({g('k_v')}*{gr(T, v)} - L_sub*{Sg}*{g('J_' + v)}, {v})" for v in "xyz") + ")")
gp = " + ".join(f"Derivative({Pm}, {v})**2" for v in "xyz")
parts.append(f"{g('F_wet')} - sqrt(2)*W*cos(theta)*{phi}*(1 - {phi})*sqrt({gp} + delta_a**2/W**2)")
parts.append(f"{w}*{g('tau_phi')}*(Derivative({phi}, t) + {g('G_lim')}) + {Sg}*{g('f_dw')} - {Sg}*{g('lam_c')}*{g('g_tl')}*{g('U_s')} - {g('F_wet')} - ("
             + " + ".join(f"Derivative({Sg}*W**2*{gr(phi, v)}, {v})" for v in "xyz") + ")")
Ic, Gc, Gu = f("I_c"), f("G_c"), f("G_u")
parts.append(f"{Gu} - Max({Gc}, 2*({w} - {Ic} - {Gc}) - {w})")
parts.append(f"phi(x, y, z, 0) - Min(Max(Min({Ic}, {Sg}) + Max({cp}*({cp} - {Gu})/Max({Gu}, 1e-100), 0), 0), 1)")
parts.append("rho_v(x, y, z, 0) - rho_vc(x, y, z)")
parts.append("T_K(x, y, z, 0) - (T_c(x, y, z) + T_off)")
s = "(" + ", ".join(parts) + ")"
e = sp.sympify(s)
print(len(e), "entries parsed")
e = sp.Tuple(*e)
names = sorted({str(q) for q in e.free_symbols} | {type(q).__name__ for q in e.atoms(sp.Function) if isinstance(q, sp.core.function.AppliedUndef)})
print(names)
open("scratch/result_expr.txt", "w").write(s)
