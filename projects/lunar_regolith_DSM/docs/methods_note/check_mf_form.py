#!/usr/bin/env python3
"""Check, with SymPy, that the methods note's Moure & Fu form of the phase-field equation is the model's equation.

    venv_workflows/bin/python docs/methods_note/check_mf_form.py --model MODEL.json

The model's phase-field equation (strong form of its F0 - div F1 = 0) is
    w_b tau_phi (phi_t + G_lim) = div(S_g W^2 grad phi + K_phi) - S_g f_dw + S_g lam_c g_tl U_s + F_wet.
The note writes it in the variables of Moure & Fu (2024, Cryst. Growth Des. 24, 7808; SI Eq. for two-phase
sublimation) as
    w_b (phi_t + G_lim) = 3 M_0 [ eps div(S_g grad phi + k_phi) - (S_g/eps) phi(1-phi)(1-2phi)
                                  + cos(theta) phi(1-phi) |grad S_g| ] + alpha_sub S_g phi^2 (1-phi)^2 (rho_v - rho_vs)/rho_i
with eps = W/sqrt 2, M_0 = 2 eps/(3 tau_phi), alpha_sub = 30 lam_c rho_i/(tau_phi rho_vs), k_phi = K_phi/W^2.
The script reads the phase-field equation from the model file (equations.phi: F0 and F1, every function substituted
except tau_phi, lam_c, w_b, G_lim, S_g and rho_vs, in 3D) and checks that F0 and each component of F1 equal tau_phi times the
corresponding parts of the note's Eq. (1), with the regularized |grad S_g|_delta of the model's F_wet, and the vapor flux J against Eq. (3). (Adopted
2026-12-07 from the second fact-check, which showed that the first version rebuilt the model's terms from this
docstring and passed a deliberately wrong model.) It then
checks the parameter relations the note states:
    d_0 rho_vs/rho_i = 15 M_0/alpha_sub              (Moure & Fu: a_1 eps/lambda_sub with a_1 = 5)
    beta_sub rho_vs/rho_i = 5 Q/(alpha_sub eps) - sqrt2 a_e (1 - rho_vs/rho_i) eps/D_v,
with beta_sub = (rho_i/rho_vs) beta_HK and beta_HK the model's beta_sub (Hertz-Knudsen), i.e. the model's tau_phi.
Prints each check and exits 1 on any failure.
"""
import argparse
import json
import sys

import sympy as sp


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--model", required=True)
    a = ap.parse_args(argv)
    m = json.load(open(a.model))
    F = m["functions"] if isinstance(m["functions"], dict) else {f["name"]: f for f in m["functions"]}

    S = sp.Symbol
    phi, W, tau, lam, rho_v, rho_vs, rho_i, theta = S("phi"), S("W"), S("tau_phi"), S("lam_c"), S("rho_v"), \
        S("rho_vs"), S("rho_i"), S("theta")
    gx, gy = S("grad_pore_mask_x"), S("grad_pore_mask_y")
    Sg = S("S_g")
    ok = True

    # The phase-field equation as the model file states it: F0 and F1 of equations.phi, every function substituted
    # (tau_phi, lam_c, w_b, G_lim, S_g and rho_vs kept as symbols: they are the note's named quantities), in 3D.
    keep = {"tau_phi", "lam_c", "w_b", "G_lim", "S_g", "rho_vs"}
    P = {p["name"]: p.get("value") for p in m["params"]}

    def expand(e):
        e = sp.sympify(e)
        for _ in range(40):
            sub = {S(n): sp.sympify(F[n]["expr"]) for n in F if S(n) in e.free_symbols and n not in keep}
            if not sub:
                return e
            e = e.xreplace(sub)
        raise RuntimeError("function substitution did not terminate")

    eq = m["equations"]["phi"]
    F0 = expand(eq["F0"]).subs({S("c_g"): P["c_g"]})
    F1 = [expand(c) for c in eq["F1"]]
    eps = W / sp.sqrt(2)
    M0 = 2 * eps / (3 * tau)
    alpha_sub = 30 * lam * rho_i / (tau * rho_vs)
    gx, gy, gz = S("grad_pore_mask_x"), S("grad_pore_mask_y"), S("grad_pore_mask_z")
    normd = sp.sqrt(gx ** 2 + gy ** 2 + gz ** 2 + Sg ** 2 * S("delta_a") ** 2 / (2 * eps ** 2))   # |grad S_g|_delta
    # note, Eq. (1): w_b(phi_t + G_lim) = 3 M_0 [eps div(S_g grad phi + k_phi) - (S_g/eps) phi(1-phi)(1-2phi)
    #                + cos(theta) phi(1-phi) |grad S_g|_delta] + alpha_sub S_g phi^2 (1-phi)^2 (rho_v - rho_vs)/rho_i.
    # The strong form F0 - div F1 = 0 equals tau_phi (LHS - RHS) = 0 exactly when F0 = tau_phi (w_b(phi_t + G_lim) - the
    # local RHS terms) and F1 = tau_phi 3 M_0 eps (S_g grad phi + k_phi), with k_phi = K_phi/W^2.
    note_F0 = tau * (S("w_b") * (S("phi_t") + S("G_lim"))
                     - 3 * M0 * (-(Sg / eps) * phi * (1 - phi) * (1 - 2 * phi)
                                 + sp.cos(theta) * phi * (1 - phi) * normd)
                     - alpha_sub * Sg * phi ** 2 * (1 - phi) ** 2 * (rho_v - rho_vs) / rho_i)
    d = sp.simplify(F0.subs(S("cos_theta"), sp.cos(theta)) - note_F0)
    print("F0 (model) - tau_phi (note's Eq. 1 without the divergence) =", d)
    ok &= d == 0
    for c, ax in zip(F1, "xyz"):
        k = expand(F["Kphi_" + ax]["expr"]) / W ** 2
        dc = sp.simplify(c - tau * 3 * M0 * eps * (Sg * S("grad_phi_" + ax) + k))
        print(f"F1_{ax} (model) - tau_phi 3 M_0 eps (S_g grad phi + k_phi)_{ax} =", dc)
        ok &= dc == 0
    K = sp.sympify(F["Kphi_x"]["expr"])
    ok &= W not in sp.simplify(K / W ** 2).free_symbols

    # Eq. (3), the vapor flux in the pore: -(D_v/T)[a_s I + (1 - a_s) grad phi grad phi/(|grad phi|^2 + delta_a^2/(2 eps^2))]
    # grad(rho_v T). The normal projector is regularized by delta_a (added 2026-12-07 after the code check found the note
    # wrote the exact n n).
    def expand_keep(e, kept):
        e = sp.sympify(e)
        for _ in range(40):
            sub = {S(n): sp.sympify(F[n]["expr"]) for n in F if S(n) in e.free_symbols and n not in kept}
            if not sub:
                return e
            e = e.xreplace(sub)
        raise RuntimeError("function substitution did not terminate")
    gp = sp.Matrix([S("grad_phi_" + ax) for ax in "xyz"])
    grT = sp.Matrix([S("T_K") * S("grad_rho_v_" + ax) + S("rho_v") * S("grad_T_K_" + ax) for ax in "xyz"])
    den = (gp.T * gp)[0] + S("delta_a") ** 2 / (2 * eps ** 2)
    a_s = S("a_s")
    J_note = -(S("D_v") / S("T_K")) * (a_s * grT + (1 - a_s) * gp * (gp.T * grT)[0] / den)
    for i, ax in enumerate("xyz"):
        dj = sp.simplify(expand_keep(F["J_" + ax]["expr"], {"a_s", "D_v"}) - J_note[i])
        print(f"J_{ax} (model) - Eq. (3) =", dj)
        ok &= dj == 0

    # equilibrium profile: eps phi'' = phi(1-phi)(1-2phi)/eps has phi = (1 - tanh(x/(2 eps)))/2, i.e. tanh(x/(sqrt2 W))
    x = S("x")
    prof = (1 - sp.tanh(x / (2 * eps))) / 2
    res = sp.simplify(eps * sp.diff(prof, x, 2) - prof * (1 - prof) * (1 - 2 * prof) / eps)
    print("profile (1 - tanh(x/(2 eps)))/2 solves the stationary equation:", res == 0,
          "; equals (1 - tanh(x/(sqrt2 W)))/2:", sp.simplify(prof - (1 - sp.tanh(x / (sp.sqrt(2) * W))) / 2) == 0)
    ok &= res == 0

    # Free-energy form (added 2026-12-07): Eq. (2) writes the phi equation as -M_0 dF/dphi + 3 M_0 eps div k_phi + ...
    # with F = int { S_g [3 f/eps + (3 eps/2)|grad phi|^2] + |grad S_g|_delta f_w } and f = phi^2(1-phi)^2/2,
    # f_w = -(cos theta/2) phi^2 (3 - 2 phi). Its variational derivative (Euler-Lagrange, 2D; |grad S_g|_delta is fixed
    # data) must give the bracket checked against the model above.
    xx, yy = S("x"), S("y")
    ph, Sgf, Gd = sp.Function("phi")(xx, yy), sp.Function("S_g")(xx, yy), sp.Function("G_d")(xx, yy)
    fdw = ph ** 2 * (1 - ph) ** 2 / 2
    fw = -sp.cos(theta) / 2 * ph ** 2 * (3 - 2 * ph)
    dens = Sgf * (3 / eps * fdw + 3 * eps / 2 * (sp.diff(ph, xx) ** 2 + sp.diff(ph, yy) ** 2)) + Gd * fw
    (el,) = sp.calculus.euler.euler_equations(dens, [ph], [xx, yy])
    dF = el.lhs   # euler_equations returns dL/dphi - div(dL/dgrad phi) = 0
    bracket = 3 * M0 * (eps * (sp.diff(Sgf * sp.diff(ph, xx), xx) + sp.diff(Sgf * sp.diff(ph, yy), yy))
                        - Sgf / eps * ph * (1 - ph) * (1 - 2 * ph) + sp.cos(theta) * ph * (1 - ph) * Gd)
    dfe = sp.simplify(sp.expand(-M0 * dF - bracket))
    print("-M_0 dF/dphi - 3 M_0 [eps div(S_g grad phi) - (S_g/eps) phi(1-phi)(1-2phi) + cos th phi(1-phi)|grad S_g|_d] =",
          dfe)
    ok &= dfe == 0
    # a flat interface carries F = 1/2 per unit area (so F is the free energy in units of 2 gamma)
    pr = sp.Symbol("p")
    e1 = sp.simplify(sp.integrate((3 / eps * pr ** 2 * (1 - pr) ** 2 / 2 + 3 * eps / 2 * (pr * (1 - pr) / eps) ** 2)
                                  * eps / (pr * (1 - pr)), (pr, 0, 1)))
    print("flat-interface free energy per unit area:", e1)
    ok &= e1 == sp.Rational(1, 2)
    # Young's law: f_w(1) - f_w(0) = -cos(theta)/2 = (gamma_gi - gamma_gv)/(2 gamma)
    jump = sp.simplify(fw.subs(ph, 1) - fw.subs(ph, 0))
    print("f_w(1) - f_w(0) =", jump)
    ok &= sp.simplify(jump + sp.cos(theta) / 2) == 0
    # previous model, wall faces: natural condition 3 eps dphi/dn + f_w'(phi) = 0  <=>  eps dphi/dn = cos th phi(1-phi)
    q = sp.Symbol("q")
    wall = sp.simplify(-sp.diff(fw.subs(ph, q), q) / 3 - sp.cos(theta) * q * (1 - q))
    print("previous model wall condition, eps dphi/dn - cos th phi(1-phi) =", wall)
    ok &= wall == 0
    # previous model, vapor (xi_v = 1, no floor): (1-phi) rho_v_t = div((1-phi) D grad rho_v) - (rho_i - rho_v) phi_t
    # equals d/dt[rho_i phi + rho_v (1-phi)] = div((1-phi) D grad rho_v)
    tt = S("t")
    pt, rv = sp.Function("phi")(tt), sp.Function("rho_v")(tt)
    Dv = S("divflux")
    old = (1 - pt) * sp.diff(rv, tt) - Dv + (rho_i - rv) * sp.diff(pt, tt)
    new = sp.diff(rho_i * pt + rv * (1 - pt), tt) - Dv
    dv = sp.simplify(old - new)
    print("previous vapor equation - conservation form =", dv)
    ok &= dv == 0

    # parameter relations, with the model's lam_c and tau_phi (Q kept as a symbol)
    d0, beta_hk, a_e, D_v, Q = S("d_0"), S("beta_sub"), S("a_e"), S("D_v"), S("Q_s")
    lam_model = sp.sympify(F["lam_c"]["expr"])
    tau_model = sp.sympify(F["tau_S041"]["expr"]) / Q
    M0m = (2 * eps / (3 * tau)).subs(tau, tau_model)
    am = (30 * lam * rho_i / (tau * rho_vs)).subs({lam: lam_model, tau: tau_model})
    r1 = sp.simplify(d0 * rho_vs / rho_i - 15 * M0m / am)
    print("d_0 rho_vs/rho_i - 15 M_0/alpha_sub =", r1)
    ok &= r1 == 0
    beta_mf = rho_i / rho_vs * beta_hk
    r2 = sp.simplify(beta_mf * rho_vs / rho_i - (5 * Q / (am * eps) - sp.sqrt(2) * a_e * (1 - rho_vs / rho_i) * eps / D_v))
    print("beta_sub rho_vs/rho_i - [5 Q/(alpha_sub eps) - sqrt2 a_e (1 - rho_vs/rho_i) eps/D_v] =", r2)
    ok &= r2 == 0
    M0_closed = rho_vs * d0 * Q / (3 * eps * (rho_i * beta_hk + sp.sqrt(2) * a_e * (rho_i - rho_vs) * eps / D_v))
    r3 = sp.simplify(M0m - M0_closed)
    print("M_0 - rho_vs d_0 Q/(3 eps [rho_i beta_HK + sqrt2 a_e (rho_i - rho_vs) eps/D_v]) =", r3)
    ok &= r3 == 0
    print("ALL CHECKS PASS" if ok else "A CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
