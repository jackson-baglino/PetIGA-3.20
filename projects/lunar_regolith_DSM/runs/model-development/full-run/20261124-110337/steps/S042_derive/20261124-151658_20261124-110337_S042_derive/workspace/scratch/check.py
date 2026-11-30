import numpy as np
import sympy as sp
import pint
import json
import sim

ureg = pint.UnitRegistry()
P = json.load(open("inputs/parameters.json"))["parameters"]
rho_i_v = P["rho_i"]["value"]; rvs_v = P["rho_vs"]["value"]; D_v_v = P["D_v"]["value"]

x, y, z, t = sp.symbols("x y z t")
X = (x, y, z)
psi = sp.Function("psi")(x, y, z)
phi = sp.Function("phi")(x, y, z, t)
rv = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
Dv = sp.Function("D_v")(T)
rho_i, dv = sp.symbols("rho_i delta_v", positive=True)
fg = psi*(1 - phi)

def div(F):
    return sum(sp.diff(F[i], X[i]) for i in range(3))

F1 = [fg*Dv*sp.diff(rv, xi) for xi in X]


def check_s1():
    vals = [sp.simplify(f.subs(psi, 0)) for f in [fg*Dv*sp.Symbol("g")]]
    u = (1*ureg.dimensionless)*(1*ureg("m^2/s"))*(1*ureg("kg/m^3")/ureg.m)
    print("S1: F1 at psi=0 ->", vals[0], "; F1 at phi=1 ->", sp.simplify((fg*Dv).subs(phi, 1)),
          "; units of F1:", u.to_base_units().units)


def check_s2():
    j = [sp.Function(f"j{i}")(x, y, z) for i in range(3)]
    lhs = psi*div(j)
    rhs = div([psi*ji for ji in j]) - sum(j[i]*sp.diff(psi, X[i]) for i in range(3))
    print("S2: psi div j - [div(psi j) - j.grad psi] =", sp.simplify(lhs - rhs))


def check_s3():
    Lp, Lg = 40e-6, 40e-6
    for w in (1e-6, 1e-6/5.9):
        xg = np.linspace(0, Lg, 400001)
        d = np.minimum(xg, Lg - xg)
        psig = 1/(1 + np.exp(d/w))
        Rg = np.trapezoid(1/psig, xg)
        ratio = (2*Lp + Lg)/(2*Lp + Rg)
        print(f"S3: w={w:.3e} m: min psi in grain = {psig.min():.3e}; int dx/psi = {Rg:.3e} m; steady J/J_free (pore resistance only outside grain) = {ratio:.3e}")


def check_s4():
    # effective diffusivity of S014 and the sim
    c014 = 1
    Deff = sp.simplify(fg*Dv/c014)
    print("S4: D_eff(S014) = flux weight / storage weight =", Deff)
    for tm in (2.0, 20.0, 200.0):
        r = sim.run("S014", 1e-6, init="uniform", tmult=tm)
        print(f"S4: S014, w=1um, t/tD={tm:5.0f}: J/Jfree (high pore) = {r['JR']:.3e}, grad/free = {r['gR']:.3e}, "
              f"contract drift = {r['drift_contract']:.3e} kg m^-2 (contract water ~ {rvs_v*120e-6:.2e} kg m^-2)")


def check_s5():
    c = sp.Symbol("c")
    W = psi*(rho_i*phi + (1 - phi)*rv)
    R_c = psi*(rho_i - rv)*sp.diff(phi, t) + c*sp.diff(rv, t) - div(F1)
    R_cons = sp.diff(W, t) - div(F1)
    diff = sp.simplify(sp.expand(R_c - R_cons))
    print("S5: R_c - (d_t W - div F1) =", sp.factor(diff), "; zero iff c = psi(1-phi):",
          sp.simplify(diff.subs(c, fg)) == 0)


def check_s6():
    q = (rvs_v*ureg("kg/m^3"))/(rho_i_v*ureg("kg/m^3"))
    print(f"S6: delta_v = rho_vs0/rho_i = {q.magnitude:.4e}, units {q.to_base_units().units}; "
          f"1/delta_v = {1/q.magnitude:.3e} (condition ratio of storage rows); machine eps = {np.finfo(float).eps:.2e}")


def R_result():
    return (psi*(rho_i - rv)*sp.diff(phi, t) + (fg + dv)*sp.diff(rv, t) - div(F1))


def check_s7():
    Wd = psi*rho_i*phi + (fg + dv)*rv
    print("S7: R - [d_t(psi rho_i phi + (psi(1-phi)+delta_v) rho_v) - div F1] =",
          sp.simplify(sp.expand(R_result() - (sp.diff(Wd, t) - div(F1)))))


def check_s8():
    xx = sp.Symbol("x")
    ps = sp.Rational(1, 2) + sp.sin(xx)/3
    ph = sp.Rational(1, 2) + sp.cos(2*xx)/4
    r = 1 + sp.sin(3*xx)/5
    D = 1 + sp.cos(xx)**2
    Fx = ps*(1 - ph)*D*sp.diff(r, xx)
    I = sp.integrate(sp.diff(Fx, xx), (xx, 0, 2*sp.pi))
    print("S8: integral over periodic cell of d_x F1 =", sp.simplify(I))
    for st in ("S014", "consistent"):
        r = sim.run(st, 1e-6, init="uniform", tmult=20.0)
        print(f"S8: sim {st}: drift of contract water = {r['drift_contract']:.3e}, drift of the conserved stored water = {r['drift_reg']:.3e} kg m^-2")


def check_s9():
    h = 0.05e-6; w = 1e-6; N = 2400
    xc = (np.arange(N) + 0.5)*h
    d = np.minimum(xc - 40e-6, 80e-6 - xc)
    ps = 1/(1 + np.exp(np.clip(d/w, -700, 700)))
    for name, c in (("no delta", ps), ("delta_v", ps + rvs_v/rho_i_v)):
        print(f"S9: {name}: min storage weight = {c.min():.3e}; max/min = {c.max()/c.min():.3e}")


def check_s10():
    print("S10: D_eff = psi(1-phi)D/(psi(1-phi)+delta_v); limits: gas ->", sp.limit((sp.Symbol('f')*sp.Symbol('D'))/(sp.Symbol('f')+dv), sp.Symbol('f'), 1),
          "; grain (f->0) ->", sp.limit((sp.Symbol('f')*sp.Symbol('D'))/(sp.Symbol('f')+dv), sp.Symbol('f'), 0))
    for w in (1e-6, 1e-6/5.9):
        for tm in (2.0, 20.0, 200.0):
            r = sim.run("consistent", w, init="uniform", tmult=tm)
            print(f"S10: consistent, w={w:.2e}, t/tD={tm:5.0f}: J/Jfree L={r['JL']:.3e} R={r['JR']:.3e}; grad/free R={r['gR']:.3e}")


def check_s11():
    R1 = R_result().subs(psi, 1).doit()
    R013 = (sp.diff(psi*(rho_i*phi + (1 - phi)*rv), t) - div(F1)).subs(psi, 1).doit()
    R014 = (psi*rho_i*sp.diff(phi, t) + sp.diff(rv, t) - div(F1)).subs(psi, 1).doit()
    print("S11: R(psi=1) - R_013(psi=1) =", sp.simplify(sp.expand(R1 - R013)))
    print("S11: R(psi=1) - R_014(psi=1) =", sp.factor(sp.simplify(sp.expand(R1 - R014))))


def check_s12():
    kgm3 = ureg("kg/m^3"); s = ureg.s; m = ureg.m
    terms = {
        "psi(rho_i-rho_v) d_t phi": (1*kgm3)/s,
        "(psi(1-phi)+delta_v) d_t rho_v": (1*ureg.dimensionless)*(1*kgm3)/s,
        "div(psi(1-phi) D_v grad rho_v)": (1*ureg("m^2/s"))*(1*kgm3)/m/m,
    }
    print("S12:", "; ".join(f"{k} -> {v.to('kg/m^3/s').units}" for k, v in terms.items()))


if __name__ == "__main__":
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11, check_s12):
        f()
