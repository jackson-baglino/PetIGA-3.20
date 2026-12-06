import sympy as sp

X4 = "(x, y, z, t)"
X3 = "(x, y, z)"
phi = "phi" + X4
rv = "rho_v" + X4
TK = "T_K" + X4
P = "pore_mask" + X3
Sg = "S_g" + X3
w = "w_wt" + X3
pe = "phi_e" + X4
a_s = "a_s" + X4


def R(arg):
    return f"(Min(Max({arg}, 0), delta_w)**2/(2*delta_w) + Max({arg} - delta_w, 0))"


def D(f, v):
    return f"Derivative({f}, {v})"


comps = []
comps.append(f"{Sg} - Min(Max({P}, 0), 1)")
comps.append(f"{w} - (delta_w + (1 - delta_w)*{Sg})")
comps.append(f"{pe} - ({phi} - {R(phi + ' - ' + Sg + ' + delta_w')} + {R(phi + ' - 1 + delta_w*' + Sg)} + {R('delta_w - ' + Sg)})")
comps.append(f"{a_s} - (delta_a + (1 - delta_a)*Min(Max(1 - {pe}/{w}, 0), 1))")
comps.append(f"f_ice{X4} - {pe}")
comps.append(f"f_gas{X4} - {w}*{a_s}")
comps.append(f"m_t{X4} - (rho_i*f_ice{X4} + {rv}*f_gas{X4})")
comps.append(f"C_v{X4} - (c_i*rho_i*{pe} + C_g*({w} - {pe}) + c_r*rho_r*(1 - {w}))")
comps.append(f"e_t{X4} - (C_v{X4}*({TK} - T_0) + L_sub*{rv}*f_gas{X4})")
comps.append(f"k_v{X4} - (k_i*{pe} + k_a*({w} - {pe}) + k_r*(1 - {w}))")
num = " + ".join(f"{D(phi, v)}*({TK}*{D(rv, v)} + {rv}*{D(TK, v)})" for v in "xyz")
den = " + ".join(f"{D(phi, v)}**2" for v in "xyz") + " + delta_a**2/W**2"
comps.append(f"G_n{X4} - ({num})/({den})")
for v in "xyz":
    comps.append(f"J_{v}{X4} + D_v({TK})*({a_s}*({TK}*{D(rv, v)} + {rv}*{D(TK, v)}) + (1 - {a_s})*{D(phi, v)}*G_n{X4})/{TK}")
comps.append(f"{D('m_t' + X4, 't')} + " + " + ".join(D(f"{Sg}*J_{v}{X4}", v) for v in "xyz"))
comps.append(f"{D('e_t' + X4, 't')} - (" + " + ".join(D(f"k_v{X4}*{D(TK, v)} - L_sub*{Sg}*J_{v}{X4}", v) for v in "xyz") + ")")
comps.append(f"F_wet{X4} - sqrt(2)*W*cos(theta)*{phi}*(1 - {phi})*sqrt({D(P,'x')}**2 + {D(P,'y')}**2 + {D(P,'z')}**2 + delta_a**2/W**2)")
comps.append(f"{w}*tau_phi{X4}*({D(phi,'t')} + G_lim{X4}) + {Sg}*f_dw{X4} - {Sg}*lam_c{X4}*g_tl{X4}*U_s{X4} - F_wet{X4} - (" +
             " + ".join(D(f"{Sg}*W**2*{D(phi, v)}", v) for v in "xyz") + ")")
comps.append(f"phi(x, y, z, 0) - Min(Max(I_c{X3}, 0), 1)")
comps.append(f"rho_v(x, y, z, 0) - rho_vc{X3}")
comps.append(f"T_K(x, y, z, 0) - (T_c{X3} + T_off)")
expr = "(" + ", ".join(comps) + ")"
e = sp.Tuple(*sp.sympify(expr))
print(len(e), "components parse OK")
names = sorted({str(f.func) for f in e.atoms(sp.Function) if isinstance(f, sp.core.function.AppliedUndef)})
syms = sorted({str(s) for s in e.free_symbols})
print("functions:", names)
print("symbols:", syms)
with open("scratch/result_expr.txt", "w") as fh:
    fh.write(expr)
print(expr)
