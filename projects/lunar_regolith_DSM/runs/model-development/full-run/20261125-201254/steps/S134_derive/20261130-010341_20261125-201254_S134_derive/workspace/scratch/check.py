"""Self-contained checks for S134 (local from_contract)."""
import math
import sympy as sp
import pint

ureg = pint.UnitRegistry()

# parameters (S123 model file / parameters.json values)
rho_i = 919.0
delta_a = 1e-5
delta_w = 1e-6
h_m = 1.5e-7
xi_g = 1.5e-7
R_gmin = 2.5e-6
ell_s = math.sqrt(h_m * R_gmin)
m_sh = ell_s / xi_g
m_w = 2.9915e-26
k_B = 1.380649e-23
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
D_wa0, T_wa0, n_wa = 2.178e-05, 273.15, 1.81
L_sub = 2.83e6


def rho_vs(T):
    P = math.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * math.log(T))
    return m_w * P / (k_B * T)


def D_v(T):
    return D_wa0 * (T / T_wa0) ** n_wa


def S_m(psi, m=m_sh):
    lo = min(max(psi, 0.0), 0.5)
    hi = max(min(psi, 1.0), 0.5)
    return (2 * lo) ** m * (1 - (2 - 2 * hi) ** m / 2)


def check_s1():
    s, l = sp.symbols('s ell_s', positive=True)
    Pm = sp.symbols('P_m')
    # local map psi = P_m; residual of psi - ell^2 lap psi - P_m
    psi_loc = Pm
    R = psi_loc - 0 - Pm  # lap of a constant P_m = 0
    print("S1: residual where P_m locally constant =", sp.simplify(R),
          "; clamp of binary P_m: Min(Max(0,0),1) =", min(max(0, 0), 1), ", Min(Max(1,0),1) =", min(max(1, 0), 1))


def check_s2():
    s = sp.symbols('s', real=True)
    l = sp.symbols('ell_s', positive=True)
    g = sp.Rational(1, 2) * sp.exp(s / l)          # grain side s<0
    p = 1 - sp.Rational(1, 2) * sp.exp(-s / l)     # pore side s>0
    rg = sp.simplify(g - l**2 * sp.diff(g, s, 2) - 0)
    rp = sp.simplify(p - l**2 * sp.diff(p, s, 2) - 1)
    jump = sp.simplify((p - g).subs(s, 0))
    djump = sp.simplify((sp.diff(p, s) - sp.diff(g, s)).subs(s, 0))
    dpg = sp.simplify(g - 0)
    dpp = sp.simplify(p - 1)
    print("S2: flat-wall elliptic residuals grain", rg, "pore", rp, "; jumps", jump, djump,
          "; psi^E - P_m grain side =", dpg, ", pore side =", dpp)


def check_s3():
    r = sp.symbols('r', positive=True)
    # 3D comparison function u = (sinh(r)/r) normalised, radial: u'' + 2u'/r - u = 0
    u3 = sp.sinh(r) / r
    res3 = sp.simplify(sp.diff(u3, r, 2) + 2 * sp.diff(u3, r) / r - u3)
    u2 = sp.besseli(0, r)
    res2 = sp.simplify(sp.diff(u2, r, 2) + sp.diff(u2, r) / r - u2)
    vals = []
    for d_over_l in [1, 2, 5, 10]:
        b3 = d_over_l / math.sinh(d_over_l)
        b2 = 1 / float(sp.besseli(0, d_over_l))
        vals.append((d_over_l, round(0.5 * math.exp(-d_over_l), 5), round(b3, 5), round(b2, 5)))
    print("S3: radial ODE residual 3D", res3, ", 2D", res2,
          "; (d/ell, flat 1/2 e^-r, 3D r/sinh r, 2D 1/I0(r)):", vals)


def check_s4():
    # Delta w = (1-delta_w)(2|dpsi|)^m/2 when P_m in {0,1} and psi^E on the same side of 1/2
    worst = 0.0
    for P in (0.0, 1.0):
        for k in range(1, 50):
            d = k / 100.0
            psiE = d if P == 0.0 else 1 - d
            dw = (1 - delta_w) * abs(S_m(psiE) - S_m(P))
            pred = (1 - delta_w) * (2 * d) ** m_sh / 2
            worst = max(worst, abs(dw - pred))
    nodes = []
    for k in [0.5, 1.5, 2.5, 3.5]:
        dpsi = 0.5 * math.exp(-k * h_m / ell_s)
        nodes.append((k, round(dpsi, 4), round((1 - delta_w) * (2 * dpsi) ** m_sh / 2, 4),
                      round(0.5 * math.exp(-k * h_m / xi_g), 4)))
    far = 10 * ell_s
    b3 = (far / ell_s) / math.sinh(far / ell_s)
    print("S4: m_sh = %.4f ; max |Delta w - identity| = %.1e ; (s/h, dpsi, dw, 1/2 e^{-s/xi_g}) at nodes:" % (m_sh, worst),
          nodes, "; at d = 10 ell_s: dpsi <= %.2e, dw <= %.2e" % (b3, (2 * b3) ** m_sh / 2))


def check_s5():
    s = sp.symbols('s', real=True)
    xi = sp.symbols('xi_g', positive=True)
    # grain side S_m(psi^E) - 0 = e^{s/xi}/2 ; pore side S_m - 1 = -e^{-s/xi}/2
    gain = sp.integrate(sp.exp(s / xi) / 2, (s, -sp.oo, 0))
    loss = sp.integrate(-sp.exp(-s / xi) / 2, (s, 0, sp.oo))
    print("S5: integral of Delta w grain side =", gain, ", pore side =", loss, ", net =", sp.simplify(gain + loss))


def check_s6():
    h = h_m
    dw1 = 0.5 * math.exp(-0.5)
    out = []
    for T in (193.15, 233.15, 273.15):
        dt = rho_i * dw1 * h**2 / (D_v(T) * delta_a * rho_vs(T))
        out.append((T, "%.3e" % rho_vs(T), "%.3e" % D_v(T), "%.2e s" % dt))
    # latent-heat cooling if the exchanged water were held as vapor at one node
    C_ice = 1960.0 * rho_i
    dT = L_sub * rho_i * dw1 / C_ice
    print("S6: Delta w at nearest node = %.4f ; (T, rho_vs, D_v, dt_snap) =" % dw1, out,
          "; L rho_i dw / (c_i rho_i) = %.0f K" % dT)
    # units of dt_snap
    q = (ureg('kg/m**3') * ureg('m')**2) / (ureg('m**2/s') * ureg('kg/m**3'))
    print("S6 units: rho_i dw h^2/(D_v delta_a rho_vs) ->", q.to_base_units().units)


def check_s7():
    # Two states that agree at a grain node but differ across the wall
    def local_map(I, G, P, gx, gy, gz):
        return ('any function of', I, G, P, gx, gy, gz)
    a = local_map(0.0, 0.0, 0.0, 1.0, 0.0, 0.0)   # grain node next to ice
    b = local_map(0.0, 0.0, 0.0, 1.0, 0.0, 0.0)   # grain node next to gas
    print("S7: inputs at the grain node equal for ice-wall and gas-wall states:", a == b)


def check_s8():
    # spurious ice under gas walls if phi_g = 1 after the snap, vs pore vapor
    need = rho_i * xi_g / 2
    pore = 50e-6
    have = rho_vs(273.15) * pore
    print("S8: water to fill the grain side, rho_i xi_g/2 = %.2e kg/m2 ; vapor in a 50 um pore at 0 C = %.2e kg/m2 ; ratio %.0f"
          % (need, have, need / have))


def check_s9():
    w, phi, da, rv, ri = sp.symbols('w phi delta_a rho_v rho_i', positive=True)
    ag = da + (1 - da) * (1 - phi)        # phi in [0,1]
    I = w * phi
    G = w * ag
    wb = sp.simplify(I + G - da * I)
    phib = sp.simplify(I / wb)
    water = sp.simplify(ri * I + rv * G - w * (ri * phi + ag * rv))
    vol = sp.simplify(I + G - w)
    print("S9: model state: I+G-delta_a I =", wb, "; phi_b =", phib,
          "; rho_i f_ice + rho_v f_gas - m_t =", water, "; f_ice+f_gas-w =", vol)


def check_s10():
    I, da = sp.symbols('I delta_a', positive=True)
    G = 1 - I
    wb = I + G - da * I
    phi = I / wb
    fi = 1 * phi
    fg = da + (1 - da) * (1 - phi)
    print("S10: w=1, I+G=1: f_ice - I =", sp.simplify(fi - I), "; f_gas - G =", sp.simplify(fg - G),
          "; f_ice/I =", sp.simplify(fi / I), "; f_gas/G =", sp.simplify(fg / G),
          "; f_ice+f_gas-(I+G) =", sp.simplify(fi + fg - 1))
    # any phi in [0,1] at w = 1: sum = 1 + delta_a phi, so both exact only if phi = 0
    p = sp.symbols('p', nonnegative=True)
    print("S10: f_ice+f_gas at w=1 for any phi =", sp.expand(p + da + (1 - da) * (1 - p)))


def check_s11():
    # psi_s back map vs model psi after the first solve: discrepancy = Delta psi of S3/S4
    vals = [(k, round(0.5 * math.exp(-k * h_m / ell_s), 4)) for k in (0.5, 1.5, 5, 20)]
    print("S11: |psi_back - psi_model| = |P_m - psi^E| at s/h:", vals)


def check_units():
    l = 1 * ureg.m
    lap = 1 / ureg.m**2
    terms = [1 * ureg.dimensionless, (l**2 * lap).to_base_units(), 1 * ureg.dimensionless]
    print("UNITS: R_psi terms", [str(t.units) for t in terms])


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7,
              check_s8, check_s9, check_s10, check_s11, check_units]:
        f()
