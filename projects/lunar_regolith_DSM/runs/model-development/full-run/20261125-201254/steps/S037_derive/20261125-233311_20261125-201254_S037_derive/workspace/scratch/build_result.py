"""Build result_expr as text and check that it parses with only the declared names."""
import sympy as sp

A = "(x, y, z, t)"
f = lambda name: f"{name}{A}"
rv, Tg, Ti, Tr = f("rho_v"), f("T_g"), f("T_i"), f("T_r")
vn, chi = f("v_n"), f("chi")
n = [f("n_x"), f("n_y"), f("n_z")]
m = [f("m_x"), f("m_y"), f("m_z")]
X = ["x", "y", "z"]
d = lambda e, v: f"Derivative({e}, {v})"
Dg = f"D_v({Tg})"

def vflux(k):  # bracket of the vapor flux component k (without -D_v)
    return f"({d(rv, X[k])} + {rv}*{d(Tg, X[k])}/{Tg})"

R1 = f"{d(rv,'t')} - " + " - ".join(d(f"{Dg}*{vflux(k)}", X[k]) for k in range(3))
def heat(rc, kk, T):
    return f"{rc}*{d(T,'t')} - " + " - ".join(d(f"{kk}*{d(T, X[k])}", X[k]) for k in range(3))
R2 = heat(f"rho_a({Tg})*c_a", "k_a", Tg)
R3 = heat("rho_i*c_i", "k_i", Ti)
R4 = heat("rho_r*c_r", "k_r", Tr)
R5 = f"{rv} - rho_vs({Tg})*(1 + d_0({Tg})*{chi}) - rho_i*beta_sub({Tg})*{vn}"
R6 = f"(rho_i - {rv})*{vn} - {Dg}*(" + " + ".join(f"{vflux(k)}*{n[k]}" for k in range(3)) + ")"
gradn = lambda T, nn: "(" + " + ".join(f"{d(T, X[k])}*{nn[k]}" for k in range(3)) + ")"
R7 = (f"(rho_i*L_sub - (rho_i*c_i - rho_a({Tg})*c_a)*({Tg} - T_0))*{vn} - k_i*{gradn(Ti, n)}"
      f" + k_a*{gradn(Tg, n)}")
R8 = f"{Ti} - {Tg}"
R9 = f"{chi} - (" + " + ".join(d(n[k], X[k]) for k in range(3)) + ")"
R10 = f"{Dg}*(" + " + ".join(f"{vflux(k)}*{m[k]}" for k in range(3)) + ")"
R11 = f"{Tr} - {Tg}"
R12 = f"k_r*{gradn(Tr, m)} - k_a*{gradn(Tg, m)}"
R13 = f"{Tr} - {Ti}"
R14 = f"k_r*{gradn(Tr, m)} - k_i*{gradn(Ti, m)}"
R15 = f"gamma_iv*(" + " + ".join(f"{n[k]}*{m[k]}" for k in range(3)) + ") - (gamma_rv - gamma_ri)"
R16 = "rho_vs(T) - m_w*p_u*2.718281828459045**(b_0 + b_1/T + b_3*T)*(T/T_u)**b_2/(k_B*T)"
R17 = "D_v(T) - D_M*(p_M/p)*(T/T_M)**alpha_D"
R18 = "d_0(T) - gamma_iv*m_w/(rho_i*k_B*T)"
R19 = "beta_sub(T) - (2*3.141592653589793*m_w/(k_B*T))**(1/2)/alpha_c"
R20 = "rho_a(T) - p*M_a/(N_A*k_B*T)"
R = [R1, R2, R3, R4, R5, R6, R7, R8, R9, R10, R11, R12, R13, R14, R15, R16, R17, R18, R19, R20]
expr = "(" + ", ".join(R) + ")"

names = ("x y z t T rho_i c_i k_i k_a c_a rho_r c_r k_r L_sub gamma_iv gamma_rv gamma_ri m_w k_B N_A M_a p "
         "T_0 alpha_c b_0 b_1 b_2 b_3 p_u T_u D_M T_M p_M alpha_D").split()
funcs = "rho_v T_g T_i T_r v_n chi n_x n_y n_z m_x m_y m_z rho_vs D_v d_0 beta_sub rho_a".split()
ns = {s: sp.Symbol(s) for s in names}
ns.update({s: sp.Function(s) for s in funcs})
ns["Derivative"] = sp.Derivative
e = sp.sympify(expr, locals=ns)
print("parsed tuple of", len(e), "residuals")
fs = set()
for r in e:
    fs |= {s.name for s in r.free_symbols}
    fs |= {type(a).__name__ for a in r.atoms(sp.core.function.AppliedUndef)}
print("names used:", sorted(fs))
assert fs <= set(names) | set(funcs)
open("scratch/result_expr.txt", "w").write(expr)
print(expr)
