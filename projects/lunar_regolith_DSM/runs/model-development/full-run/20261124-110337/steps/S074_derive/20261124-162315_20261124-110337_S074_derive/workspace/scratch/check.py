"""Checks for S074: conductivity interpolation that removes the O(eps) G_a term."""
import sympy as sp
import numpy as np
from scipy.integrate import quad
import pint

ur = pint.UnitRegistry()

p, xi, eps, A, c, ka, ki = sp.symbols('phi xi epsilon A c k_a k_i', positive=True)
rho = sp.Function('rho')  # resistivity 1/k(phi)

phi0 = 1/(1+sp.exp(-xi/eps))
g = p**2*(1-p)**2
Pq = 30*sp.integrate(g, (p, 0, p))          # cumulative weight P(phi)
Q = (1-p)**2*(6*p**2+3*p+1)                  # (1-P)/(1-phi)
qf = Q/p                                     # (1-P)/(phi(1-phi))
s_new = p*(47*p-17)/30

# parameters.json values
KI, KA = 2.29, 0.02
EPS = 8.584e-07
RHO_I, L, BETA, A1 = 919.0, 2830000.0, 7.333258921749189, 5.0
D0, RVS0 = 1.0151700098076288e-09, 0.0008486852771236627
DRVS = 8.152099600e-05


def rho_arith(ph):
    return 1/(KA + (KI-KA)*ph)


def rho_new(ph):
    s = ph*(47*ph-17)/30
    return 1/KA - (1/KA - 1/KI)*s


def check_s1():
    # inner heat: (k T')' = -A phi0'  ->  k T' = c - A phi0 ; Theta' = (c - A phi0) rho(phi0) - c/k_a
    T_p = (c - A*phi0)*rho(phi0)            # T' = flux/k
    k = 1/rho(phi0)
    r1 = sp.simplify(sp.diff(k*T_p, xi) + A*sp.diff(phi0, xi))
    Thp = T_p - c/ka
    lim_gas = sp.limit(((c - A*phi0)/(ka + 0*phi0)) - c/ka, xi, -sp.oo)
    print('S1: d/dxi(k T\') + A phi0\' =', r1, '; Theta\' with k(0)=k_a at gas end ->', lim_gas)


def check_s2():
    r1 = sp.simplify(sp.diff(Pq, p) - 30*g)
    r2 = sp.factor(1 - Pq)
    r3 = sp.simplify((1-Pq) - (1-p)**3*(6*p**2+3*p+1))
    # numeric check of int w Theta = int (1-P) Theta' with arithmetic k, c=1, A=0.3
    e = 1.0
    cc, AA = 1.0, 0.3
    ph = lambda x: 1/(1+np.exp(-x/e))
    w = lambda x: 30*ph(x)**2*(1-ph(x))**2*ph(x)*(1-ph(x))/e
    Thp = lambda x: (cc - AA*ph(x))*rho_arith(ph(x)) - cc/KA
    Th = lambda x: quad(Thp, -60, x, limit=400)[0]
    lhs = quad(lambda x: w(x)*Th(x), -40, 40, limit=400)[0]
    rhs = quad(lambda x: (1-(10*ph(x)**3-15*ph(x)**4+6*ph(x)**5))*Thp(x), -60, 60, limit=400)[0]
    print('S2: P\' - 30 g =', r1, '; 1-P =', r2, '; (1-P) - (1-phi)^3(6phi^2+3phi+1) =', r3,
          '; numeric int w Theta = %.8e, int (1-P) Theta\' = %.8e' % (lhs, rhs))


def check_s3():
    # dxi = eps dphi/(phi(1-phi)); integrand (1-P) Theta'
    integrand = (1-p)**3*(6*p**2+3*p+1)*((c - A*p)*rho(p) - c/ka)*eps/(p*(1-p))
    target = eps*(c*qf*(rho(p) - 1/ka) - A*Q*rho(p))
    r = sp.simplify(sp.expand(integrand - target))
    # reproduce S058 with arithmetic k: c-coefficient = -(r-1) I_k/k_a, A-coefficient = -I_k/k_a
    Ik = 0.0415149867
    Rc = quad(lambda x: float(qf.subs(p, x))*(rho_arith(x) - 1/KA), 0, 1)[0]
    RA = quad(lambda x: float(Q.subs(p, x))*rho_arith(x), 0, 1)[0]
    print('S3: integrand - eps[c q (rho-1/k_a) - A Q rho] =', r,
          '; arithmetic k: R_c = %.6e vs -(r-1)I_k/k_a = %.6e ; R_A = %.6e vs I_k/k_a = %.6e'
          % (Rc, -(KI/KA-1)*Ik/KA, RA, Ik/KA))


def check_s5():
    # q > 0 on (0,1): factors (1-phi)^2 >= 0, 6phi^2+3phi+1 > 0 (discriminant < 0), 1/phi > 0
    disc = sp.discriminant(6*p**2+3*p+1, p)
    xs = np.linspace(1e-6, 1-1e-6, 100001)
    qv = sp.lambdify(p, qf)(xs)
    print('S5: discriminant of 6phi^2+3phi+1 =', disc, '; min q on (0,1) grid = %.3e (>0)' % qv.min(),
          '; arithmetic k: rho-1/k_a <= 0 on [0,1]:', bool(np.all(rho_arith(xs) - 1/KA <= 0)))


def check_s6():
    s = sp.Function('s')
    rr = 1/ka - (1/ka - 1/ki)*s(p)
    e0 = sp.simplify(rr.subs(s(p), 0) - 1/ka)
    e1 = sp.simplify(rr.subs(s(p), 1) - 1/ki)
    cond = sp.simplify(qf*(rr - 1/ka) + (1/ka - 1/ki)*qf*s(p))
    print('S6: rho(s=0) - 1/k_a =', e0, '; rho(s=1) - 1/k_i =', e1,
          '; q(rho - 1/k_a) + (1/k_a - 1/k_i) q s =', cond)


def check_s7():
    a = sp.symbols('a')
    s = p + a*p*(1-p)
    sol = sp.solve(sp.integrate(sp.expand(qf*s), (p, 0, 1)), a)
    s_sol = sp.factor(s.subs(a, sol[0]))
    zero = sp.integrate(sp.expand(qf*s_new), (p, 0, 1))
    # general quadratic with s(0)=0, s(1)=1 is p + a p(1-p): unique
    xs = np.linspace(0, 1, 200001)
    sv = sp.lambdify(p, s_new)(xs)
    print('S7: a =', sol, '; s =', s_sol, '; int q s =', zero,
          '; min s = %.6f at phi = %.6f (17/94 = %.6f); max s = %.6f' % (sv.min(), xs[sv.argmin()], 17/94, sv.max()))


def check_s8():
    kp = ka*ki/(ki - (ki - ka)*s_new)
    e0 = sp.simplify(kp.subs(p, 0) - ka)
    e1 = sp.simplify(kp.subs(p, 1) - ki)
    r = sp.simplify(1/kp - (1/ka - (1/ka - 1/ki)*s_new))
    f = sp.lambdify(p, kp.subs({ka: KA, ki: KI}))
    xs = np.linspace(0, 1, 200001)
    kv = f(xs)
    psi = sp.symbols('psi')
    kg = sp.symbols('k_g')
    keff = psi*kp + (1-psi)*kg
    b0 = sp.simplify(keff.subs(p, 0) - (psi*ka + (1-psi)*kg))
    b1 = sp.simplify(keff.subs(p, 1) - (psi*ki + (1-psi)*kg))
    print('S8: k_p(0)-k_a =', e0, '; k_p(1)-k_i =', e1, '; 1/k_p - rho =', r,
          '; min k_p/k_a = %.5f, max k_p/k_i = %.5f, k_p > 0 on [0,1]: %s'
          % (kv.min()/KA, kv.max()/KI, bool(kv.min() > 0)),
          '; k_eff at phi=0,1 minus S060 k_eff:', b0, b1)


def check_s9():
    RA = sp.integrate(sp.expand(Q*(1/ka - (1/ka - 1/ki)*s_new)), (p, 0, 1))
    diff = sp.simplify(RA - (sp.Rational(76, 105)/ka + sp.Rational(5, 84)/ki))
    RAv = 76/105/KA + 5/84/KI
    lam = A1*EPS*RHO_I/(D0*RVS0)
    tau_new = EPS*lam/A1*(BETA + DRVS*L*EPS*RAv)
    Ik = 0.0415149867
    tau_old = EPS*lam/A1*(BETA + DRVS*L*EPS*Ik/KA)
    lam2 = A1*(EPS/2)*RHO_I/(D0*RVS0)
    tau_half = (EPS/2)*lam2/A1*(BETA + DRVS*L*(EPS/2)*RAv)
    # units
    t1 = (1*ur.s/ur.m)
    t2 = (1*ur.kg/ur.m**3/ur.K)*(1*ur.J/ur.kg)*(1*ur.m)*(1*ur.m*ur.K/ur.W)
    tau_u = (1*ur.m)*(1*ur.dimensionless)*t1
    print('S9: R_A - (76/(105 k_a) + 5/(84 k_i)) =', diff,
          '; R_A = %.5f m K/W (old I_k/k_a = %.5f); tau_phi = %.6e s (S058/S060: %.6e); heat part/leading = %.3e;'
          ' tau(eps/2)/tau(eps) = %.6f' % (RAv, Ik/KA, tau_new, tau_old, DRVS*L*EPS*RAv/BETA, tau_half/tau_new),
          '; units:', t1.to_base_units().units, ',', t2.to_base_units().units, '; tau ->', tau_u.to_base_units().units)


def solv_xi(rho_fun, cc, AA, e=1.0):
    """int w Theta dxi computed directly in xi (no integration by parts)."""
    ph = lambda x: 1/(1+np.exp(-x/e))
    w = lambda x: 30*ph(x)**3*(1-ph(x))**3/e
    Thp = lambda x: (cc - AA*ph(x))*rho_fun(ph(x)) - cc/KA
    xg = np.linspace(-60*e, 60*e, 240001)
    tp = Thp(xg)
    Th = np.concatenate([[0], np.cumsum(0.5*(tp[1:]+tp[:-1])*np.diff(xg))])
    return np.trapezoid(w(xg)*Th, xg)


def check_s10():
    e = EPS
    c_arith = solv_xi(rho_arith, 1.0, 0.0, e)
    c_new = solv_xi(rho_new, 1.0, 0.0, e)
    a_new = solv_xi(rho_new, 0.0, 1.0, e)
    a_arith = solv_xi(rho_arith, 0.0, 1.0, e)
    c_new_half = solv_xi(rho_new, 1.0, 0.0, e/2)
    print('S10: direct xi quadrature of int w Theta per unit c: arithmetic %.5e (pred -(r-1) eps I_k/k_a = %.5e), new %.3e'
          ' (eps/2: %.3e); per unit A: new %.6e (pred -eps R_A = %.6e), arithmetic %.6e (pred %.6e)'
          % (c_arith, -(KI/KA-1)*e*0.0415149867/KA, c_new, c_new_half, a_new,
             -e*(76/105/KA+5/84/KI), a_arith, -e*0.0415149867/KA))


def check_s11():
    # temperature jump J = int [Theta' - (G_i - G_a) H] dxi, G_i - G_a = (c-A)/k_i - c/k_a
    H = sp.Heaviside(p - sp.Rational(1, 2))
    jc = sp.integrate(sp.apart((0 - s_new)/(p*(1-p)), p), (p, 0, sp.Rational(1, 2))) + \
        sp.integrate(sp.apart((1 - s_new)/(p*(1-p)), p), (p, sp.Rational(1, 2), 1))
    jc = sp.nsimplify(sp.simplify(jc))
    rnew = 1/ka - (1/ka - 1/ki)*s_new
    jA = sp.integrate(sp.apart(sp.simplify(rnew/(1-p)), p), (p, 0, sp.Rational(1, 2))) + \
        sp.integrate(sp.apart(sp.simplify((rnew - 1/(ki*p))/(1-p)), p), (p, sp.Rational(1, 2), 1))
    jA = sp.simplify(jA)
    # numeric check by direct xi integration, new k
    def J(rho_fun, cc, AA, e=1.0):
        ph = lambda x: 1/(1+np.exp(-x/e))
        f = lambda x: (cc - AA*ph(x))*rho_fun(ph(x)) - cc/KA - ((cc-AA)/KI - cc/KA)*(x > 0)
        return quad(f, -60*e, 0, limit=400)[0] + quad(f, 0, 60*e, limit=400)[0]
    Jc_num = J(rho_new, 1, 0); JA_num = J(rho_new, 0, 1)
    Jc_ar = J(rho_arith, 1, 0); JA_ar = J(rho_arith, 0, 1)
    jcv = float((1/KA - 1/KI)*jc); jAv = float(jA.subs({ka: KA, ki: KI}))
    # size: drive change m*J vs beta v for the latent part
    print('S11: J/eps = c (1/k_a - 1/k_i) j_c - A j_A with j_c =', jc, ', j_A =', jA,
          '; numeric new: J_c/eps = %.6e (formula %.6e), J_A/eps = %.6e (formula %.6e); arithmetic: J_c/eps = %.4e, J_A/eps = %.4e'
          % (Jc_num, jcv, JA_num, -jAv, Jc_ar, JA_ar),
          '; latent part of jump in drive units / beta: rho_vs\' L eps j_A/beta = %.3e' % (DRVS*L*EPS*jAv/BETA))


def check_s12():
    lam = sp.symbols('lambda_phi')
    print('S12: lambda_phi unchanged: with v = 0 and c = 0 the inner T is uniform for any k, so int w Theta = 0 ->'
          ' the static solvability of S058 S2 is unchanged; a1 eps rho_i/(d0 rho_vs0) = %.6e' % (A1*EPS*RHO_I/(D0*RVS0)))


def check_result():
    names = dict(x=sp.Symbol('x'), y=sp.Symbol('y'), z=sp.Symbol('z'), t=sp.Symbol('t'))
    expr = sp.sympify(open('scratch/result.txt').read(), locals={'phi': sp.Function('phi'), 'psi': sp.Function('psi'),
                                                                   'k_eff': sp.Function('k_eff')})
    vals = dict(k_a=KA, k_i=KI, k_g=1.7, eps=EPS, a1=A1, beta_hk=BETA, drho_vs0=DRVS, L_sub=L, rho_i=RHO_I,
                d0=D0, rho_vs0=RVS0)
    lamv = A1*EPS*RHO_I/(D0*RVS0)
    tauv = EPS*lamv/A1*(BETA + DRVS*L*EPS*(76/105/KA+5/84/KI))
    vals.update(lambda_phi=lamv, tau_phi=tauv)
    subs = {sp.Symbol(k): v for k, v in vals.items()}
    out = []
    for i, R in enumerate(expr):
        Rn = R.subs(subs)
        if i == 0:
            X, Y, Z, T = sp.symbols('x y z t')
            ph = sp.Function('phi')(X, Y, Z, T); ps = sp.Function('psi')(X, Y, Z)
            Rn = Rn.subs(sp.Function('k_eff')(ph, ps), ps*KA*KI/(KI - (KI-KA)*ph*(47*ph-17)/30) + (1-ps)*1.7)
            Rn = sp.simplify(Rn)
        out.append(Rn)
    print('RESULT: residuals at parameters.json values:', out, '; free symbols:',
          sorted({str(s) for R in expr for s in R.free_symbols}))


def check_s13():
    # jump-free proof ingredients: int H/phi = ln 2, int_0^{1/2} 1/(1-phi) = ln 2
    a = sp.integrate(1/p, (p, sp.Rational(1, 2), 1))
    b = sp.integrate(1/(1-p), (p, 0, sp.Rational(1, 2)))
    pf = sp.simplify(1/(p*(1-p)) - (1/p + 1/(1-p)))
    # alternative integer-coefficient switch (sextic)
    s6 = -2*p**2 + 6*p**3 - 3*p**4 - 2*p**5 + 2*p**6
    z = sp.integrate(sp.expand(qf*s6), (p, 0, 1))
    RA6 = sp.integrate(sp.expand(Q*(1/ka - (1/ka - 1/ki)*s6)), (p, 0, 1))
    xs = np.linspace(0, 1, 100001); v = sp.lambdify(p, s6)(xs)
    print('S13: int_{1/2}^1 dphi/phi =', a, '; int_0^{1/2} dphi/(1-phi) =', b, '; 1/(phi(1-phi)) - 1/phi - 1/(1-phi) =', pf,
          '; sextic alt: s(1) =', s6.subs(p, 1), ', int q s =', z, ', R_A =', sp.simplify(RA6),
          ', min s = %.4f, max s = %.4f' % (v.min(), v.max()))


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
              check_s11, check_s12, check_s13, check_result]:
        f()
