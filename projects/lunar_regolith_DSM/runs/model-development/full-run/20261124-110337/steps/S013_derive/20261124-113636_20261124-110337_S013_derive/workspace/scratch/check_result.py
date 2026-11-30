import sympy as sp
s = ("psi(x, y, z)*(rho_i - rho_v(x, y, z, t))*Derivative(phi(x, y, z, t), t)"
     " + psi(x, y, z)*(1 - phi(x, y, z, t))*Derivative(rho_v(x, y, z, t), t)"
     " - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x)"
     " - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y)"
     " - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z)")
x, y, z, t = sp.symbols("x y z t")
R = sp.sympify(s)
psi = sp.Function("psi")(x, y, z); phi = sp.Function("phi")(x, y, z, t); rv = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t); rho_i = sp.Symbol("rho_i")
W = psi * (rho_i * phi + (1 - phi) * rv)
F1 = [psi * (1 - phi) * sp.Function("D_v")(T) * sp.diff(rv, v) for v in (x, y, z)]
Rc = sp.diff(W, t) - sum(sp.diff(F1[k], v) for k, v in enumerate((x, y, z)))
print("parsed; R - [dW/dt - div F1] =", sp.simplify(sp.expand(R.doit() - Rc)))
print("free symbols:", R.free_symbols, "functions:", {f.func for f in R.atoms(sp.Function)})
