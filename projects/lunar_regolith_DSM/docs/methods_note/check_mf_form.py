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
The script takes every function from the model file, forms (model RHS)/tau_phi - (note RHS) for symbolic fields and
gradients, and checks it simplifies to 0 (in 2D, with the regularized norm |grad S_g| of the model's F_wet). It then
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

    # local (non-divergence) terms of the model's RHS: - S_g f_dw + S_g lam_c g_tl U_s + F_wet, divided by tau_phi
    sub2d = {S("grad_pore_mask_z"): 0, S("grad_phi_z"): 0}
    f_dw, g_tl = sp.sympify(F["f_dw"]["expr"]), sp.sympify(F["g_tl"]["expr"]).subs(S("c_g"), 30)
    U_s = rho_v / rho_vs - 1
    F_wet = sp.sympify(F["F_wet"]["expr"]).xreplace({S("cos_theta"): sp.cos(theta)}).subs(sub2d)
    model_local = (-Sg * f_dw + Sg * lam * g_tl * U_s + F_wet) / tau

    eps = W / sp.sqrt(2)
    M0 = 2 * eps / (3 * tau)
    alpha_sub = 30 * lam * rho_i / (tau * rho_vs)
    normS = sp.sqrt(gx ** 2 + gy ** 2 + Sg ** 2 * S("delta_a") ** 2 / W ** 2)     # the model's regularized |grad S_g|
    note_local = 3 * M0 * (-(Sg / eps) * phi * (1 - phi) * (1 - 2 * phi) + sp.cos(theta) * phi * (1 - phi) * normS) \
        + alpha_sub * Sg * phi ** 2 * (1 - phi) ** 2 * (rho_v - rho_vs) / rho_i
    d = sp.simplify(model_local - note_local)
    print("local terms: model/tau_phi - note =", d)
    ok &= d == 0

    # divergence terms: div(S_g W^2 grad phi + K_phi)/tau_phi = 3 M_0 eps div(S_g grad phi + K_phi/W^2): the factor
    flux_factor = sp.simplify(W ** 2 / tau - 3 * M0 * eps)
    print("flux prefactor: W^2/tau_phi - 3 M_0 eps =", flux_factor)
    ok &= flux_factor == 0
    K = sp.sympify(F["Kphi_x"]["expr"])
    print("K_phi_x / W^2 =", sp.simplify(K / W ** 2), "(free of W: %s)" % (W not in (K / W ** 2).free_symbols))
    ok &= W not in sp.simplify(K / W ** 2).free_symbols

    # equilibrium profile: eps phi'' = phi(1-phi)(1-2phi)/eps has phi = (1 - tanh(x/(2 eps)))/2, i.e. tanh(x/(sqrt2 W))
    x = S("x")
    prof = (1 - sp.tanh(x / (2 * eps))) / 2
    res = sp.simplify(eps * sp.diff(prof, x, 2) - prof * (1 - prof) * (1 - 2 * prof) / eps)
    print("profile (1 - tanh(x/(2 eps)))/2 solves the stationary equation:", res == 0,
          "; equals (1 - tanh(x/(sqrt2 W)))/2:", sp.simplify(prof - (1 - sp.tanh(x / (sp.sqrt(2) * W))) / 2) == 0)
    ok &= res == 0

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
