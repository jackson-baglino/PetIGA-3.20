import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
k = "(psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)"
C = "(psi(x, y, z)*phi(x, y, z, t)*C_i + psi(x, y, z)*(1 - phi(x, y, z, t))*C_a + (1 - psi(x, y, z))*C_g)"
E = C + "*(T(x, y, z, t) + T_abs0 - T0) - rho_i*L_sub*psi(x, y, z)*phi(x, y, z, t)"
s = "Derivative(" + E + ", t)" + "".join(
    " - Derivative(" + k + "*Derivative(T(x, y, z, t), %s), %s)" % (c, c) for c in "xyz")
print(s)
names = {n: sp.Symbol(n) for n in "x y z t C_i C_a C_g k_i k_a k_g rho_i L_sub T0 T_abs0".split()}
names.update({n: sp.Function(n) for n in ["psi", "phi", "T"]})
names["Derivative"] = sp.Derivative
e = parse_expr(s, local_dict=names, evaluate=False)
print("free:", sorted(map(str, e.free_symbols)))
print("functions:", sorted({str(f.func) for f in e.atoms(sp.Function)}))
# compare with check.py R
import importlib.util, sys
spec = importlib.util.spec_from_file_location("chk", "scratch/check.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
Rm = m.R.doit()
Rm = Rm.subs({s_: sp.Symbol(str(s_)) for s_ in Rm.free_symbols})
print("e - R(check.py) =", sp.expand(e.doit() - Rm))
