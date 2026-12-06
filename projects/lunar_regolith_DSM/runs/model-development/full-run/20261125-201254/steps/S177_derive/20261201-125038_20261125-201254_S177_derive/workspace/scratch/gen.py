import sympy as sp
X = "(x, y, z, t)"; G = "(x, y, z)"
ph = f"phi{X}"; rv = f"rho_v{X}"; TK = f"T_K{X}"; S = f"S_g{G}"
A = f"({S}*a_s({ph}) + eps_c*(1 - {S}))"
def Jc(c):
    return f"(-eps_c*(1 - {S})*D_v({TK})*Derivative({rv}*{TK}, {c})/{TK})"
m = f"rho_i*{S}*{ph} + {rv}*{A}"
Rm = f"Derivative({m}, t)" + "".join(f" + Derivative({S}*J_{c}{X} + {Jc(c)}, {c})" for c in "xyz")
Cv = f"(c_i*rho_i*{S}*{ph} + C_g*{S}*(1 - {ph}) + c_r*rho_r*(1 - {S}))"
kv = f"(k_i*{S}*{ph} + k_a*{S}*(1 - {ph}) + k_r*(1 - {S}))"
e = f"{Cv}*({TK} - T_0) + L_sub*{rv}*{A}"
Re = f"Derivative({e}, t)" + "".join(
    f" - Derivative({kv}*Derivative({TK}, {c}) - L_sub*({S}*J_{c}{X} + {Jc(c)}), {c})" for c in "xyz")
Ra = f"a_s({ph}) - (delta_a + (1 - delta_a)*g_c({ph}))"
B1 = "eps_c - eps_q*l_g/(L_s - eps_q*(L_s - l_g))"
B2 = "delta_a*(1 + delta_a)/2 - eps_c"
B3 = "eps_c - 1/10000"
expr = f"({Rm}, {Re}, {Ra}, {B1}, {B2}, {B3})"
e_ = sp.sympify(expr)
print(len(e_))
# no-grain check of Rm: S_g = 1
print(expr)
