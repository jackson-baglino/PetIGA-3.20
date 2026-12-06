import keyword
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

R = ("psi(x, y, z)*Derivative(phi(x, y, z, t), t)"
     " - 2/tau_sub*psi(x, y, z)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(2*phi(x, y, z, t) - 1)"
     " - 2*alpha_src*psi(x, y, z)*(rho_vs/rho_i)*((rho_v(x, y, z, t) - rho_vsI(T(x, y, z, t)))/rho_vsI(T(x, y, z, t)))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2"
     " - 2*eps/tau_sub*(Derivative(psi(x, y, z), x)**2 + Derivative(psi(x, y, z), y)**2 + Derivative(psi(x, y, z), z)**2)**(1/2)*cosd(theta)*phi(x, y, z, t)*(1 - phi(x, y, z, t))"
     " - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), x), x)"
     " - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), y), y)"
     " - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), z), z)")
print(R)
x, y, z, t = sp.symbols("x y z t")
names = ["tau_sub", "alpha_src", "rho_vs", "rho_i", "eps", "theta"]
loc = {n: sp.Symbol(n, positive=True) for n in names}
loc.update({n: sp.Symbol(n) for n in "xyzt"})
for f in ["psi", "phi", "rho_v", "T", "rho_vsI", "cosd"]:
    loc[f] = sp.Function(f)
loc["Derivative"] = sp.Derivative
e = parse_expr(R, local_dict=loc)
print("parsed; free symbols:", sorted(map(str, e.free_symbols)))
print("functions:", sorted({str(a.func) for a in e.atoms(sp.Function)}))
print("keywords used as names:", [n for n in names + ["psi", "phi", "rho_v", "T", "rho_vsI", "cosd"] if keyword.iskeyword(n)])
# compare with psi * (S7 pore equation) + boundary replacement, built independently here
X = (x, y, z)
ph = loc["phi"](x, y, z, t); ps = loc["psi"](x, y, z)
ta, ep, al = loc["tau_sub"], loc["eps"], loc["alpha_src"]
Tf = loc["T"](x, y, z, t)
sig = (loc["rho_v"](x, y, z, t) - loc["rho_vsI"](Tf)) / loc["rho_vsI"](Tf)
s7 = sp.diff(ph, t) - (2 * ep**2 / ta * sum(sp.diff(ph, v, 2) for v in X) + 2 / ta * ph * (1 - ph) * (2 * ph - 1)
                       + 2 * al * loc["rho_vs"] / loc["rho_i"] * sig * ph**2 * (1 - ph) ** 2)
gpsi = sp.sqrt(sum(sp.diff(ps, v) ** 2 for v in X))
gdot = sum(sp.diff(ps, v) * sp.diff(ph, v) for v in X)
wet = 2 * ep / ta * gpsi * loc["cosd"](loc["theta"]) * ph * (1 - ph)
# psi*S7 = R + (2 eps^2/tau) grad psi.grad phi + wet  ->  R = psi*S7 - (2eps^2/tau) grad psi.grad phi - wet
print("final - [psi*S7 - (2eps^2/tau) grad psi.grad phi - wetting] =",
      sp.simplify(sp.expand(e.doit() - (ps * s7 - 2 * ep**2 / ta * gdot - wet))))
# psi = 1 reduction
print("final(psi=1) - S7 =", sp.simplify(e.subs(loc["psi"](x, y, z), 1).doit() - s7))
