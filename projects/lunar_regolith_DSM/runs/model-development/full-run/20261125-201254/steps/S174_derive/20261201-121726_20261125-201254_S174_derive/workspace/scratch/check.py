"""Checks for S174: grain-side phi (extension) for the S164 model."""
import numpy as np
import sympy as sp
from scipy.linalg import eigh

dw_v, da_v = 1e-6, 1e-5

# ---------------------------------------------------------------- helpers
def N0(x):
    return np.where((x >= 0) & (x < 1), x**2/2, np.where((x >= 1) & (x < 2), (-2*x**2 + 6*x - 3)/2,
                    np.where((x >= 2) & (x < 3), (3-x)**2/2, 0.0)))
def dN0(x):
    return np.where((x >= 0) & (x < 1), x, np.where((x >= 1) & (x < 2), -2*x + 3,
                    np.where((x >= 2) & (x < 3), -(3-x), 0.0)))

def phi_e_np(phi, S):
    sig = np.maximum(S, dw_v); w = dw_v + (1-dw_v)*S
    lam = w/(dw_v + (1-dw_v)*sig); kap = (1-dw_v)*(1-sig)/(1-sig+dw_v/2); a = sig - dw_v
    r = np.minimum(np.maximum(phi - a, 0), dw_v)
    return lam*(phi - kap*(r**2/(2*dw_v) + np.maximum(phi - a - dw_v, 0)))

def setup(nj=30, j0=8):
    """1D quadratic B-splines, unit knot spacing h = W = 1; control j has support [j-2, j+1].
    pore_mask controls m_j = 1 for j >= j0 (pore), 0 below (grain)."""
    gp, gw = np.polynomial.legendre.leggauss(4)
    xs = np.concatenate([e + (gp+1)/2 for e in range(nj-2)])
    ws = np.concatenate([gw/2 for e in range(nj-2)])
    B = np.array([N0(xs - j + 2) for j in range(nj)])
    dB = np.array([dN0(xs - j + 2) for j in range(nj)])
    m = (np.arange(nj) >= j0).astype(float)
    return xs, ws, B, dB, m, m @ B, m @ dB

def sim1d(theta, model, dt, T=50.0, init=False, eps_d=2.5e-4, nj=30, j0=8):
    """Galerkin IGA of the phi equation along the wall normal (U_s = 0, ice above the wall).
    model 'S164': flux S_g W^2 phi'. model 'new': + W^2 (1-S_g)[p + eps_d (1-p)] phi'."""
    xs, ws, B, dB, m, S, g = setup(nj, j0)
    w = dw_v + (1-dw_v)*S
    p = g**2/(g**2 + da_v**2)
    K = S + ((1-S)*(p + eps_d*(1-p)) if model == "new" else 0.0)
    c = np.cos(np.radians(theta)); G = np.sqrt(g**2 + S**2*da_v**2)
    Kmat = (dB*ws*K) @ dB.T
    phi = m.copy()                      # from_contract: phi = 1 at pore controls, 0 at grain controls
    if init:                            # one-time extension: K_g-harmonic on grain controls
        Kg = (dB*ws*((1-S)*(p + eps_d*(1-p)))) @ dB.T
        Gi = np.where(m == 0)[0]; Pi = np.where(m == 1)[0]
        phi[Gi] = np.linalg.solve(Kg[np.ix_(Gi, Gi)], -Kg[np.ix_(Gi, Pi)] @ phi[Pi])
        phi = np.clip(phi, 0, 1)
    lo, hi = phi.min(), phi.max()
    for k in range(int(round(T/dt))):
        old = phi.copy()
        for it in range(40):
            ph = phi @ B; pho = old @ B
            f = 2*ph*(1-ph)*(1-2*ph); fp = 2*(1 - 6*ph + 6*ph**2)
            wet = np.sqrt(2)*c*ph*(1-ph)*G; wetp = np.sqrt(2)*c*(1-2*ph)*G
            R = B @ (ws*(w*(ph - pho)/dt + S*f - wet)) + Kmat @ phi
            J = (B*ws*(w/dt + S*fp - wetp)) @ B.T + Kmat
            d = np.linalg.solve(J, R); phi = phi - d
            if np.abs(d).max() < 1e-13:
                break
        lo = min(lo, phi.min()); hi = max(hi, phi.max())
    ph = phi @ B; fg = w - phi_e_np(ph, S); band = (S > 0) & (S < 1)
    return lo, hi, fg[band].max()

# ---------------------------------------------------------------- symbols
x, y, z, t = sp.symbols("x y z t", real=True)
W, da, dw, eps_d, cth = sp.symbols("W delta_a delta_w epsilon_d cos_theta", positive=True)
gx, gy, gz, px, py, pz = sp.symbols("g_x g_y g_z p_x p_y p_z", real=True)
Sg, phi, c = sp.symbols("S_g phi c", real=True)


def check_s2():
    lo, hi, gas = sim1d(160, "S164", 0.05)
    lo2, hi2, _ = sim1d(20, "S164", 1.0)
    print(f"S164 1D IGA, fill 0, theta=160, dt=0.05 tau: min control {lo:.4f}, max control {hi:.4f}; "
          f"theta=20, dt=tau: min {lo2:.4f}, max {hi2:.6f}")


def check_s3():
    # partition of unity: phi_h = sum_pore N_j*1 + sum_grain N_j*c, S_g = sum_pore N_j
    N = sp.symbols("N1:4", nonnegative=True)
    m = [1, 0, 0]
    S = sum(Ni*mi for Ni, mi in zip(N, m))
    pu = {N[2]: 1 - N[0] - N[1]}
    ice = sp.simplify((sum(Ni*mi for Ni, mi in zip(N, m)) + c*sum(Ni*(1-mi) for Ni, mi in zip(N, m)) - (S + c*(1-S))).subs(pu))
    gas = sp.simplify((c*sum(Ni*(1-mi) for Ni, mi in zip(N, m)) - c*(1-S)).subs(pu))
    # spurious ice under gas: phi_e(c(1-S), S) for S = 0.7, c in {0, 0.5, 1}
    vals = [float(phi_e_np(np.array(cc*(1-0.7)), np.array(0.7))) for cc in (0.0, 0.5, 1.0)]
    # gas under ice for any c in [0,1], all S
    Ss = np.linspace(0, 1, 2001)
    fg = max(float(np.max(dw_v + (1-dw_v)*Ss - phi_e_np(Ss + cc*(1-Ss), Ss))) for cc in np.linspace(0, 1, 11))
    print(f"ice-side phi_h - (S+c(1-S)) = {ice}; gas-side phi_h - c(1-S) = {gas}; "
          f"f_ice under gas at S_g=0.7 for c=0,0.5,1: {vals}; max f_gas under ice over c,S: {fg:.3e} (1.5 delta_w = 1.5e-6)")


def projector():
    g = sp.Matrix([gx, gy, gz])
    return g*g.T/(g.dot(g) + da**2/W**2), g


def check_s5():
    P, g = projector()
    ev = P.subs({gx: 3, gy: 0, gz: 0, W: 1, da: sp.Rational(1, 10)}).eigenvals()
    sym = sp.simplify(P - P.T) == sp.zeros(3)
    Pg = sp.simplify(P*g - g*(g.dot(g))/(g.dot(g) + da**2/W**2))
    tan = sp.simplify(P*sp.Matrix([-gy, gx, 0]))
    zero = P.subs({gx: 0, gy: 0, gz: 0})
    print(f"P symmetric: {sym}; P g - p g = {list(Pg)}; P t = {list(tan)}; eigenvalues at |g|=3, delta_a/W=0.1: {ev}; P(g=0) = 0: {zero == sp.zeros(3)}")


def check_s6():
    P, g = projector()
    I = sp.eye(3)
    K = W**2*(Sg*I + (1-Sg)*(P + eps_d*(I - P)))
    rng = np.random.default_rng(1)
    mins = []
    for _ in range(2000):
        sub = {gx: rng.normal()*10**rng.uniform(-6, 2), gy: rng.normal(), gz: rng.normal()*rng.uniform(0, 2),
               W: 1, da: 1e-5, Sg: rng.uniform(0, 1), eps_d: 2.5e-4}
        mins.append(min(np.linalg.eigvalsh(np.array(K.subs(sub), dtype=float))))
    Kpore = sp.simplify(K.subs(Sg, 1) - W**2*I)
    print(f"K_g + S_g W^2 I at S_g=1 minus W^2 I: {list(Kpore)}; min eigenvalue over 2000 random states: {min(mins):.3e} (>0: {min(mins) > 0})")


def check_s7():
    P, g = projector()
    I = sp.eye(3)
    gp = sp.Matrix([px, py, pz])
    F1 = W**2*(Sg*gp + (1-Sg)*(P*gp + eps_d*(gp - P*gp)))
    diff = sp.simplify((F1 - W**2*Sg*gp).subs({Sg: 1}))
    diff0 = sp.simplify((F1 - W**2*Sg*gp).subs({gx: 0, gy: 0, gz: 0, Sg: 1}))
    print(f"F1_new - F1_S164 at S_g=1: {list(diff)}; at S_g=1, grad pore_mask=0: {list(diff0)}")


def check_s8():
    lam, U, G, tau, w, Gl = sp.symbols("lambda_c U_s G_p tau_phi w G_lim", real=True)
    for val in (0, 1):
        f = 2*phi*(1-phi)*(1-2*phi); gt = 30*phi**2*(1-phi)**2
        Fw = sp.sqrt(2)*W*cth*phi*(1-phi)*G
        loc = (Sg*f - Sg*lam*gt*U - Fw).subs(phi, val)
        print(f"phi={val}: local terms = {sp.simplify(loc)}; flux W^2 K grad(const) = 0; phi_t = 0, G_lim = 0 -> R_phi = 0")
    S = np.linspace(0, 1, 11)
    print("f_gas at phi=1 over S_g in [0,1]:", float(np.max(np.abs(dw_v + (1-dw_v)*S - phi_e_np(np.ones_like(S), S)))))


def wall_eig(theta, ext, eps=2.5e-4, L=12.0, n=2400):
    s = np.linspace(0, L, n+1); ds = s[1]-s[0]; sm = 0.5*(s[1:]+s[:-1])
    Sf = lambda q: np.where(q < 1, q**2/2, np.where(q < 2, 1-(2-q)**2/2, 1.0))
    gf = lambda q: np.where(q < 1, q, np.where(q < 2, 2-q, 0.0))
    S = Sf(sm); g = gf(sm); p = g**2/(g**2 + da_v**2)
    K = S + ((1-S)*(p + eps*(1-p)) if ext else 0.0)
    Sn = Sf(s); gn = gf(s)
    V = 2*Sn + np.sqrt(2)*np.cos(np.radians(theta))*np.sqrt(gn**2 + Sn**2*da_v**2)
    wn = dw_v + (1-dw_v)*Sn
    lump = np.full(n+1, ds); lump[0] *= .5; lump[-1] *= .5
    A = np.diag(V*lump)
    for i in range(n):
        k = K[i]/ds
        A[i, i] += k; A[i+1, i+1] += k; A[i, i+1] -= k; A[i+1, i] -= k
    return eigh(A, np.diag(wn*lump), eigvals_only=True, subset_by_index=[0, 0])[0]


def check_s9():
    out = {th: round(wall_eig(th, True), 4) for th in (20, 60, 90, 120, 140, 160)}
    print("lowest decay rate (units 1/tau_phi) of u = 1 - phi at an ice-covered wall, new operator:", out)


def check_s10():
    n = sp.symbols("n", real=True)
    q = sp.Function("q")
    a, b = sp.symbols("a b", real=True)
    S_, p_, ph = sp.Function("S")(n), sp.Function("p")(n), sp.Function("phi")(n)
    flux = W**2*(1-S_)*(p_ + eps_d*(1-p_))*sp.Diff(ph, n) if False else W**2*(1-S_)*(p_ + eps_d*(1-p_))*sp.Derivative(ph, n)
    # fundamental theorem: int_a^b d(flux)/dn dn = flux(b) - flux(a); verify on a polynomial sample first
    Ssam, psam, phsam = 1 - n**2/2, n*(2-n), n**3 - n
    fs = W**2*(1-Ssam)*(psam + eps_d*(1-psam))*sp.diff(phsam, n)
    ftc = sp.simplify(sp.integrate(sp.diff(fs, n), (n, 0, 2)) - (fs.subs(n, 2) - fs.subs(n, 0)))
    ends = flux.subs(n, b) - flux.subs(n, a)
    val = sp.simplify(ends.subs({sp.Function("S")(a): 1, sp.Function("S")(b): 0, sp.Function("p")(b): 0}))
    print(f"FTC on a sample profile: {ftc}; band integral of d/dn[normal grain flux] with S(a)=1 (pore end), "
          f"S(b)=0, p(b)=0 (grain end): {val}")


def check_s11():
    rng = np.random.default_rng(2)
    worst = np.inf
    for _ in range(5000):
        A = rng.normal(size=(3, 3)); K = A @ A.T
        Bm = rng.normal(size=(3, 3)); H = Bm @ Bm.T
        worst = min(worst, np.trace(K @ H))
    f = 2*phi*(1-phi)*(1-2*phi); gt = 30*phi**2*(1-phi)**2
    fac = [sp.factor(f), sp.factor(gt), sp.factor(phi*(1-phi))]
    print(f"min tr(K H) over 5000 random psd pairs: {worst:.3e} (>=0); local terms factor phi(1-phi): {fac}")


def check_s12():
    S = np.array([0.0]); print("f_ice = phi_e(phi=1, S_g=0) =", float(phi_e_np(np.array([1.0]), S)[0]), "= delta_w")


def check_s13():
    fi, w, rv, ri, L, C, T0, T = sp.symbols("f_ice w rho_v rho_i L_sub C_v T_0 T_K", real=True)
    a_s = da + (1-da)*(1 - fi/w)
    fg = w - fi
    m_t = ri*fi + rv*w*a_s
    m_out = ri*fi + rv*fg
    e_t = C*(T-T0) + L*rv*w*a_s
    e_out = C*(T-T0) + L*rv*fg
    print(f"m_t - m_out = {sp.factor(sp.simplify(m_t - m_out))}; e_t - e_out = {sp.factor(sp.simplify(e_t - e_out))}")


def check_s14():
    S = np.linspace(0, 1, 2001)
    band = float(np.max(phi_e_np(np.ones_like(S), S) - phi_e_np(S, S)))
    deep = float(phi_e_np(np.array([1.0]), np.array([0.0]))[0] - phi_e_np(np.array([0.0]), np.array([0.0]))[0])
    print(f"init raises stored ice by at most {band:.3e} in the band (phi: S_g -> 1) and {deep:.3e} deep in a grain (phi: 0 -> 1)")


def check_s15():
    rows = []
    for th in (20, 160):
        for dt in (0.01, 1.0):
            a = sim1d(th, "new", dt, init=False); b = sim1d(th, "new", dt, init=True)
            rows.append(f"theta={th} dt={dt}: no init min {a[0]:.4f} max {a[1]:.4f} gas {a[2]:.1e} | init min {b[0]:.4f} max {b[1]:.6f} gas {b[2]:.1e}")
    print("; ".join(rows))


def check_s16():
    lo = 100*dw_v
    hi = 0.1*np.pi/180*np.sin(np.radians(20))
    ch = 2.5e-4
    print(f"eps_d bounds: 100 delta_w = {lo:.2e} <= eps_d = {ch:.2e} <= 0.1 deg * sin 20 deg = {hi:.2e}: {lo <= ch <= hi}; "
          f"sqrt(lo*hi) = {np.sqrt(lo*hi):.2e}; angle shift at 20 deg <= {np.degrees(ch/np.sin(np.radians(20))):.3f} deg")


def check_units():
    import pint
    u = pint.UnitRegistry()
    Wq = 1.5e-7*u.m; tau = 0.1*u.s; phit = 1/u.s; grad = 1/u.m; gq = 1/u.m
    terms = {
        "w tau phi_t": (1*tau*phit).to_base_units(),
        "S_g f'": 1*u.dimensionless,
        "F_wet": (Wq*(gq**2 + (1e-5/Wq)**2)**0.5).to_base_units(),
        "div(W^2 S grad phi)": (Wq**2*grad/u.m).to_base_units(),
        "div(W^2 P grad phi)": (Wq**2*(gq*gq*grad/(gq**2 + (1e-5/Wq)**2))/u.m).to_base_units(),
    }
    print({k: str(v.units) for k, v in terms.items()})


if __name__ == "__main__":
    for f in [check_s2, check_s3, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
              check_s11, check_s12, check_s13, check_s14, check_s15, check_s16, check_units]:
        print(f"[{f.__name__}]", end=" "); f()
