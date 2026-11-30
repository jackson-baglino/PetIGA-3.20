# 20261125-201254_S135_derive

Run `20261130-011134_20261125-201254_S135_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One derivation step from the S123 model and S133, following the answers to S134.Q1-Q3. from_contract stays local: contract quantities, pore_mask and grad pore_mask only, with no initialize entry. (1) Make the grain indicator a local closed-form expression of pore_mask and grad pore_mask, in place of the unknown psi_s, which jumps at the first solve. It must be exact where there is no grain. Bound how it differs near grains. Otherwise, show that the psi_s jump exchanges no water or energy. (2) Re-derive how the gas fraction and the stored water, energy and ice depend on the ice field on the grain side of the smoothed grain surface. Its value inside a grain must create no gas and store nothing. A local fill (for example 0) must then leave no gas layer under ice that touches a grain (req. 4.5). Keep the ice field within its bounds without the S120 extension term. State whether that term is removed. (3) Show that the no-grain equations are unchanged from S107. (4) The back map is exact on the ice, temperature and vapor fields. Bound the forward departure in the wall band. Show that water and energy counted through the output fractions are conserved in time. For each change, state the residual at t = 0 in each equation and its effect on stored water and energy. Keep checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field (order parameter), 1 in ice and 0 in gas; at grain nodes its local fill is 0 | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S107) | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (S107) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore and 0 in grain at the control points, evaluated with the field basis (A2); its gradient is given | 1 | 1 | introduced |
| $S_g$ | local pore indicator S_g(x,y,z) = min(max(P_m,0),1); replaces S_m(psi_s) | 1 | 1 | introduced |
| $w$ | storage weight (pore weight) w(x,y,z) = delta_w + (1 - delta_w) S_g; independent of time | 1 | 1 | introduced |
| $\phi_e$ | stored ice content phi_e(x,y,z,t): phi capped at the pore indicator by C^1 ramps of width delta_w; equals phi where S_g = 1 | 1 | 0.5 | introduced |
| $R_\delta$ | ramp function R_delta(X) = min(max(X,0),delta_w)^2/(2 delta_w) + max(X - delta_w, 0), inlined in result_expr | 1 | 0 | introduced |
| $r_\delta$ | derivative of the ramp, r_delta(X) = min(max(X,0),delta_w)/delta_w | 1 | 0 | introduced |
| $a_s$ | gas share of the pore weight, delta_a + (1 - delta_a) clamp(1 - phi_e/w); replaces a_g(phi) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice volume fraction = phi_e | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction = w a_s | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_v$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $k_v$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $G_n$ | projected gradient (grad phi . grad(rho_v T_K))/(\|grad phi\|^2 + delta_a^2/W^2) (S078/S107) | $\mathrm{K\,kg\,m^{-3}}$ | 0.0001 | introduced |
| $J_x$ | x component of the water flux per gas-weighted area, using a_s; the physical flux is S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_y$ | y component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_z$ | z component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air, D_wa0 (T_K/T_wa0)^n_wa (S107) | $\mathrm{m^{2}\,s^{-1}}$ | 1.3e-05 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S107) | $\mathrm{s}$ | 10 | introduced |
| $G_{lim}$ | growth limiter (S107), max(0, eps_v rho_vs/max(rho_v, rho_fl) - 1) max(phi_t, 0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S107) | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1-phi)^2 (S107) | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 (S107) | 1 | 0.001 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S107) | 1 | 30 | introduced |
| $F_{wet}$ | wetting term of the phi equation, with \|grad P_m\| in place of \|grad S_m\| | 1 | 1e-05 | introduced |
| $T_0$ | run temperature in kelvin, the energy reference (S107) | $\mathrm{K}$ | 200 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S107) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $W$ | ice-gas interface width, resolution length, = h_m (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\theta$ | Young contact angle (run condition) | 1 | 1.57 | introduced |
| $\delta_w$ | storage-weight floor and ramp width of phi_e (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S087), 1e-5 | 1 | 1e-05 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S107) | $\mathrm{K}$ | 273 | introduced |
| $I_c$ | contract ice fraction given at t = 0 (ice_fraction), I_c(x,y,z) | 1 | 0.5 | introduced |
| $\rho_{v,c}$ | contract vapor density given at t = 0 | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_c$ | contract temperature in degrees C given at t = 0 (solver convention, carried in K units as in S107) | $\mathrm{K}$ | -73 | introduced |
| $h$ | mesh spacing 0.15 um (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $p$ | polynomial degree of the B-spline basis (2 in PetIGA quadratic runs) | 1 | 2 | introduced |
| $s$ | coordinate normal to a flat wall, 0 at the voxel boundary, negative in the grain | $\mathrm{m}$ | 1e-07 | introduced |
| $H$ | sharp voxel pore indicator of the gridded input (1 in pore voxels) | 1 | 1 | introduced |
| $\kappa_g$ | grain-surface curvature, at most 1/R_gmin | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $E_c$ | energy per volume counted through the output fractions, with the air volume f_gas - delta_a f_ice | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\Delta M$ | water exchanged per wall area by the first grain-side relaxation of phi | $\mathrm{kg\,m^{-2}}$ | 5e-11 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: The aux field pore_mask reaches the quadrature points as $P_m=\sum_AN_AP_A$, with the same nonnegative B-spline basis as the fields (degree $p=2$ in PetIGA runs), and $P_A\in\{0,1\}$ sampled at the control (Greville) points. Its gradient is $\nabla P_m=\sum_AP_A\nabla N_A$. The harness contract has $I_c=G_c=0$ at grain points and $I_c+G_c=1$ at pore points.
- **A3.** A3: Following the S134 answers as the work order summarizes them (the S134 file is not in inputs/): from_contract is local (contract quantities, pore_mask and its gradient only), with no initialize entry.
- **A4.** A4: As in S091.Q2, storage rates are written with the clamps inactive; this is exact for $\phi\in[0,1]$, which S10 shows is invariant.

## Derivation

### S1. Local grain indicator from pore_mask

The unknown $\psi_s$ jumps at the first solve because local back maps cannot produce its elliptic solution. I replace $S_m(\psi_s)$ everywhere by the clamped geometry input itself. That input is local, has no time derivative and no equation, so nothing can jump.

$$
S_g=\min(\max(P_m,0),1),\qquad P_m(\mathbf x)=\sum_A N_A(\mathbf x)P_A,\ P_A\in\{0,1\}
$$

*Uses:* given, A2. *Operation:* definition: substitute $S_m(\psi_s)\to S_g$ and $\nabla S_m\to\nabla P_m$; delete the $\psi_s$ field and its equation. *Checked by:* `check_s1` in `scratch/check.py`: S1: p=2: S range [0.000,1.000] ; ... S1: no grain: max |sum_A N_A - 1| = 2.2e-16 -> S_g = 1, grad S_g = 0

### S2. How S_g differs near grains

The B-spline basis is nonnegative and sums to 1, so $S_g\in[0,1]$, and $S_g=1$ exactly wherever no grain control point is active. At a flat wall, $dS_g/ds$ is a degree-$(p-1)$ B-spline centered on the voxel boundary. So $S_g\ne H$ only for $|s|<ph/2$, the net shift is zero and $\int|\nabla S_g|ds=1$. Globally, $\int(1-S_g)dV=h^d\sum_A(1-P_A)$, the voxel volume of the input.

$$
S_g=H\ \text{for}\ |s|\ge\tfrac{ph}{2},\quad \int(S_g-H)\,ds=0,\quad \int|\partial_sS_g|ds=1,\quad \text{shift at curved walls}=\frac{ph^2\kappa_g}{24}
$$

*Uses:* S1. *Operation:* partition of unity of B-splines; 1D Cox-de Boor evaluation for p = 1, 2, 3; 2D disk. *Checked by:* `check_s1` in `scratch/check.py`: S1: p=2: band (0<S<1) = [-0.997h, +0.997h] (half-width p h/2 = 1.0h) ; int(S-H) ds = +1.80e-03 h (grid step 0.004h) ; int|S'| ds = 1.000000 ; 2D disk: grain area model 448.0000 h^2 ; voxel count = 448.0000 h^2 ; curved-wall shift: B-spline p h^2 kappa/24 = 7.50e-10 m ; S123 ell_s^2 kappa/2 = 7.50e-08 m

### S3. Storage weight fixed in time: no snap

With $w$ built from $S_g$, $w$ depends only on the fixed input, so $\partial_tw\equiv0$ identically, and $w$ at $t=0$ is its value for all time. The S133 S1 transfer of $\rho_i\delta_a$ in bulk ice therefore cannot occur: $w=1$ exactly in the pore.

$$
w=\delta_w+(1-\delta_w)S_g,\qquad \partial_tw=0,\qquad w|_{P_m=1}=1
$$

*Uses:* S1. *Operation:* substitute $S_g$ for $S_m$ in $w$; differentiate in $t$. *Checked by:* `check_s8` in `scratch/check.py`: S8: bulk ice: w(P=1) = 1.0000000000 at t = 0 and all t (no snap) ; S123 snap transferred rho_i delta_a = 9.19e-03 kg m^-3

### S4. Stored ice content: phi capped at the pore indicator

With a local fill of 0 at grain nodes, $\phi$ interpolates to $\phi_h=\sum_{\text{pore}}N_A\phi_A\le S_g$. That is the pore weight times the pore-node ice share, so $\phi$ itself, not $w\phi$, is the ice content. I cap it at the pore indicator with $C^1$ ramps of width $\delta_w$, so grain-node values above the fill add nothing. The cap equals $\phi$ exactly where $S_g=1$ and is 0 where $S_g=0$.

$$
\phi_e=\phi-R_\delta(\phi-S_g+\delta_w)+R_\delta(\phi-1+\delta_wS_g)+R_\delta(\delta_w-S_g),\quad R_\delta(X)=\frac{\min(\max(X,0),\delta_w)^2}{2\delta_w}+\max(X-\delta_w,0)
$$

*Uses:* S1, S3. *Operation:* definition; evaluation on a grid of $(\phi,S_g)$ and symbolic evaluation at $S_g=0,1$. *Checked by:* `check_s2` in `scratch/check.py`: S2: S=1: max|phi_e - phi| over phi in [-0.2,1.2] = 0.0e+00 ; S=0: max|phi_e| over phi in [0,1] = 1.5e-16 ; over S in [0,1], phi in [0,1]: max(phi_e - w) = 0.00e+00 (<= 0), min phi_e = -1.44e-17 (>= 0), min increment = -1.1e-16 (>= 0) ; max |phi_e - phi| for phi <= S = 5.000e-07 = 0.500 delta_w ; sympy S=0 at phi = 1/3, 1-delta, 1: [0, 0, 0]

### S5. Gas share and output fractions

I write the gas share as the S107 $a_g$ with $\phi\to\phi_e/w$, and the fractions as $f_{ice}=\phi_e$ and $f_{gas}=wa_s$. S4 gives $0\le\phi_e\le w$, so the clamp in $a_s$ is never active on $\phi\in[0,1]$. This gives the exact volume identity below. In a grain, $f_{ice}=0$ and $f_{gas}=\delta_w$ for every $\phi$.

$$
a_s=\delta_a+(1-\delta_a)\min\!\big(\max(1-\tfrac{\phi_e}{w},0),1\big),\quad f_{ice}=\phi_e,\quad f_{gas}=wa_s=w-f_{ice}+\delta_af_{ice}
$$

*Uses:* S4. *Operation:* substitute $\phi_e/w$ for $\phi$ in $a_g$; expand $wa_s$ with the clamp inactive. *Checked by:* `check_s7` in `scratch/check.py`: S7: max |f_gas - delta_a f_ice - (w - f_ice)| = 1.7e-16

### S6. Stored water, energy, conductivity and flux in terms of phi_e

Each S107 storage and transport term weights ice by $w\phi$, gas by $w(1-\phi)$ or $wa_g$, and grain by $1-w$. I replace these with $\phi_e$, $w-\phi_e$ (or $wa_s$) and $1-w$, so no term sees a gas layer that the fractions do not contain. The flux keeps the S107 projector and weight $S_g$.

$$
m_t=\rho_i\phi_e+\rho_vwa_s,\ \ C_v=c_i\rho_i\phi_e+C_g(w-\phi_e)+c_r\rho_r(1-w),\ \ k_v=k_i\phi_e+k_a(w-\phi_e)+k_r(1-w),\ \ \mathbf J=-\tfrac{D_v}{T_K}\big[a_s\nabla(\rho_vT_K)+(1-a_s)\nabla\phi\,G_n\big]
$$

*Uses:* S4, S5. *Operation:* substitution of S4 and S5 into the S107 $m_t$, $C_v$, $e_t$, $k_v$, $\mathbf J$. *Checked by:* `check_s6` in `scratch/check.py`: S6: max |new - S107| at S_g = 1, phi in [-0.3,1.3]: w 0.0e+00, phi_e 0.0e+00, a_s 0.0e+00, m_t 0.0e+00, C_v 0.0e+00, k_v 0.0e+00

### S7. No gas layer under ice touching a grain (req. 4.5)

Under ice with fill 0, $\phi_h=S_g$, so $\phi_e=S_g$ up to $\delta_w/2$ and $f_{gas}$ is at the floor. Any grain-node value in $[0,1]$ only raises $\phi_h$ toward the cap, where $\phi_e\to w$. So no choice of grain-node values creates more than floor-level gas. The S123-type dependence $wa_g(\phi)$ with the same $S_g$ would leave a layer of $0.234h$.

$$
f_{gas}\le\delta_a+\tfrac32\delta_w\ \text{in the band},\qquad \int f_{gas}\,ds=4\times10^{-4}h\ \ (\text{vs }0.234h\ \text{for }wa_g(\phi))
$$

*Uses:* S5, S6. *Operation:* evaluate $f_{gas}$ on a 1D quadratic B-spline wall with pore nodes at 1 and grain nodes at 0 or random in [0,1]. *Checked by:* `check_s3` in `scratch/check.py`: S3: fill 0 under ice: gas per wall area, new = 3.97e-04 h ; old f_gas = w a_g(phi) = 0.234 h ; 200 random grain-node values in [0,1]: max f_gas anywhere = 1.050e-05 ; bound delta_a + 1.5 delta_w = 1.150e-05

### S8. Storage rates by the chain rule

Since $\partial_tw=0$ and the clamp in $a_s$ is inactive, $m_t=\rho_vw+(\rho_i-(1-\delta_a)\rho_v)\phi_e$. Its time derivative gives $F_0$ of the water equation exactly. The same holds for $e_t$, with $\phi_e'=1-r_\delta(\phi-S_g+\delta_w)+r_\delta(\phi-1+\delta_wS_g)$. At $S_g=1$ both reduce to the S107 dm_dt and de_dt.

$$
\partial_tm_t=\big(\rho_i-(1-\delta_a)\rho_v\big)\phi_e'\,\partial_t\phi+wa_s\,\partial_t\rho_v,\quad \partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}\big(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi\big)
$$

*Uses:* S3, S6. *Operation:* product and chain rule; symbolic comparison. *Checked by:* `check_s4` in `scratch/check.py`: S4: d m_t/dt - dm_dt = 0 ; d e_t/dt - de_dt = 0 ; at S_g = 1: dm_dt - dm_dt(S107) = 0 ; de_dt - de_dt(S107) = 0 ; S2: max |phi_e' - central difference| = 6.61e-05 (round-off of the 1e-12 step)

### S9. Phase-field equation without the S120 extension term

The $\phi$ equation keeps the S107 form with $S_m\to S_g$ and $|\nabla S_m|\to|\nabla P_m|$. $\mathbf F_{ex}$ is removed. It existed to carry the pore-edge $\phi$ into the grain side so that $w\phi$ would count ice there. By S4, grain-side values no longer enter any stored quantity, and $\mathbf F_{ex}$ needed $\nabla\psi_s$, which no longer exists.

$$
w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi)=0,\quad F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+\delta_a^2/W^2}
$$

*Uses:* S1, S4. *Operation:* substitute $S_g$ into the S123 $R_\phi$; delete $\mathbf F_{ex}$. *Checked by:* `check_s6` in `scratch/check.py`: S6: |grad S_g|_n = 6.6667e+01 = delta_a/W = 6.6667e+01 (S107 gpsi_n at psi_s = 1)

### S10. phi stays in [0,1] without the extension term

At $\phi=0$ and $\phi=1$, every local term vanishes. At an interior minimum with $\phi=0$, $\nabla\cdot(S_gW^2\nabla\phi)=S_gW^2\nabla^2\phi\ge0$, and $\phi_t+G_{lim}$ has the sign of $\phi_t$, so $\phi_t\ge0$; the maximum at 1 is the mirror case. Since $w\ge\delta_w>0$, the continuum maximum principle holds everywhere. Deep in a grain, the fill 0 is a fixed point, and any value there stores nothing (S4).

$$
\big(S_gf'-S_g\lambda_cg'U-F_{wet}\big)\big|_{\phi\in\{0,1\}}=0,\quad \operatorname{sign}(\phi_t+G_{lim})=\operatorname{sign}\phi_t\ \Rightarrow\ 0\le\phi\le1
$$

*Uses:* S9. *Operation:* evaluate the local terms at $\phi\in\{0,1\}$; maximum principle. *Checked by:* `check_s5` in `scratch/check.py`: S5: local terms at phi=0: 0, at phi=1: 0 ; sign(phi_t + G_lim) = sign(phi_t) for limiter factors 0, 1, 1e3: True ; deep-grain rate at phi = 0: 0 ; storage phi_e(phi, 0) for phi in [0,1] = 1.5e-16

### S11. No-grain equations equal S107

With $P_m\equiv1$: $S_g=1$, $\nabla S_g=0$, $w=1$, $\phi_e=\phi$ for every $\phi$, and $a_s=a_g$. Also $|\nabla S_g|_n=\delta_a/W$, as for S107 with $\psi_s=1$. Every function and both storage rates are identical, and the removed $\psi_s$ equation was decoupled, with solution 1 there.

$$
P_m\equiv1:\ (S_g,w,\phi_e,a_s,m_t,C_v,k_v,e_t,\mathbf J,R_\phi)=(S_m,w,\phi,a_g,m_t,C_v,k_v,e_t,\mathbf J,R_\phi)_{S107}
$$

*Uses:* S2, S4, S6, S8, S9. *Operation:* substitute $P_m=1$, $\nabla P_m=0$ and compare with S107 term by term. *Checked by:* `check_s6` in `scratch/check.py`: S6: max |new - S107| at S_g = 1, phi in [-0.3,1.3]: w 0.0e+00, phi_e 0.0e+00, a_s 0.0e+00, m_t 0.0e+00, C_v 0.0e+00, k_v 0.0e+00 ; S4: at S_g = 1: dm_dt - dm_dt(S107) = 0 ; de_dt - de_dt(S107) = 0

### S12. Local back map and the forward departure in the wall band

from_contract uses only local quantities: $\phi=\min(\max(I_c,0),1)$, $\rho_v=\rho_{v,c}$ and $T_K=T_c+T_{off}$; there is no $\psi_s$ entry. At pore nodes $\phi_e=\phi$, so the round trip is exact. At grain nodes $I_c=0$ gives the fill 0, and $f_{ice}=0$ for any $\phi$. Between nodes, with $\phi_h=I_h\le S_g$, the forward map departs from the interpolated input by at most $\delta_w/2$ in ice and $\delta_a+2\delta_w$ in gas.

$$
|f_{ice}-I_h|\le\tfrac12\delta_w,\qquad |f_{gas}-G_h|\le\delta_a+2\delta_w,\qquad \phi_b=\phi\ \text{where}\ \phi\le S_g-\delta_w\ (\text{all pore nodes})
$$

*Uses:* S4, S5. *Operation:* compose forward and back maps at nodes; evaluate on 100 harness states on a 1D wall. *Checked by:* `check_s7` in `scratch/check.py`: S7: forward departure in the band (100 harness states): max |f_ice - I_h| = 5.00e-07 (0.50 delta_w) ; max |f_gas - G_h| = 1.05e-05 (delta_a + 2 delta_w = 1.20e-05) ; back map at pore nodes: max |phi_b - phi| = 0.0e+00 ; grain nodes: f_ice = 1.5e-16 for every phi

### S13. Water and energy through the output fractions are conserved

Water counted as $\rho_if_{ice}+\rho_vf_{gas}$ equals $m_t$ identically, so its integral changes only by the boundary flux $S_g\mathbf J\cdot\mathbf n$, which is zero in a closed sample. Energy counted with the air volume $f_{gas}-\delta_af_{ice}=w-f_{ice}$ (S5) equals $e_t$ identically and is conserved the same way. Counting the grain as $1-f_{ice}-f_{gas}$ instead differs by the stated $\delta_a$ term.

$$
\frac{d}{dt}\!\int\!(\rho_if_{ice}+\rho_vf_{gas})dV=\frac{d}{dt}\!\int\!E_c\,dV=0,\quad E_c-e_t\big|_{\text{naive}}=\delta_af_{ice}(C_g-c_r\rho_r)(T_K-T_0)
$$

*Uses:* S5, S6, S8. *Operation:* substitute S5 into the output-fraction totals; integrate the conservation laws over the closed domain. *Checked by:* `check_s7` in `scratch/check.py`: S7: max rel |m_t - (rho_i f_ice + rho_v f_gas)| = 1.4e-11 ; max rel |E_c - e_t| = 4.4e-15 ; naive-count gap minus delta_a f_ice (C_g - c_r rho_r)(T-T_0) = 9.4e-10 ; naive gap size per kelvin per unit ice fraction = 24.3 J m^-3 K^-1

### S14. Residuals at t = 0 and their effect on stored water and energy

(a) $S_g$: no $\psi_s$ residual exists and $\partial_tw=0$, so $R_m$ and $R_e$ get no source, and bulk ice no longer loses $\rho_i\delta_a$. (b) $\phi_e$: the fill-0 state stores the input ice to $\delta_w/2$ instead of leaving a $0.234h$ gas layer. (c) $R_\phi\ne0$ in the band ($|S_gf'|\le0.155$) drives grain-side $\phi$, but that exchanges at most $\Delta M=5.3\times10^{-11}$ kg m$^{-2}$, $1.3\times10^6$ times less than the S123 fill demand. (d) Removing $\mathbf F_{ex}$ changes no stored quantity.

$$
\Delta M=\rho_i\!\int\!\big[\phi_e(1)-\phi_e(\phi_h)\big]ds=5.3\times10^{-11}\,\mathrm{kg\,m^{-2}}\le\rho_i\delta_w\tfrac{ph}{2},\qquad L_{sub}\Delta M=1.5\times10^{-4}\,\mathrm{J\,m^{-2}}
$$

*Uses:* S3, S4, S7, S9. *Operation:* evaluate each residual on the fill-0 state of a 1D quadratic B-spline wall; integrate the change of $\rho_i\phi_e$ when all grain nodes rise from 0 to 1. *Checked by:* `check_s8` in `scratch/check.py`: S8: fill 0 under ice: max |S_g f'(phi_h)| in band = 0.155 (nonzero residual) ; water exchanged if every grain node rises 0 -> 1: 5.28e-11 kg m^-2 ; bound rho_i delta_w p h/2 = 1.38e-10 ; S123 fill demand rho_i xi_g/2 = 6.89e-05 kg m^-2 ; ratio = 1.3e+06 ; latent energy L dM = 1.49e-04 J m^-2

### S15. Wall-band width against the S087/S091 wall bounds

The band of $S_g$ is fixed by the mesh, so the old $\xi_g$ bounds must hold for its profile. Its excess thermal resistance is 0.21 to 0.32 of the exponential profile at $\xi_g=h$, which met the heat bound, and it has no leak beyond $ph/2$. The contact-angle lower bound, carried over by moment equivalence ($\xi_{eq}=4.3$ to $5.0\times10^{-8}$ m), holds for $30^\circ\le\theta\le150^\circ$ but fails at $20^\circ$ and $160^\circ$ ($7.4\times10^{-8}$ m).

$$
\frac{\Delta r_{B}}{\Delta r_{exp}}=0.21\ (\text{air}),\ 0.32\ (\text{ice});\qquad \xi_{eq}=\sqrt{\tfrac{p}{24}}\,h=4.3\times10^{-8}\,\mathrm m<7.4\times10^{-8}\,\mathrm m\ \text{at}\ \theta=20^\circ,160^\circ
$$

*Uses:* S2. *Operation:* integrate $1/k$ across the wall for both profiles; first and second moments of $dS/ds$; evaluate the S123 $\xi_g$ contact-angle bound. *Checked by:* `check_s9` in `scratch/check.py`: S9: air-grain wall ratio = 0.207 ; ice-grain wall ratio = 0.318 ; theta= 20: S087 contact-angle lower bound = 7.44e-08 m ; xi_eq(2nd moment) = 4.33e-08 ; xi_eq(1st) = 5.00e-08 ; met: False/False ; theta=30..150: met True/True ; theta=160: met False/False

### S16. Collected equations and units

The result is the tuple of definitions, the three field equations and the local back map, each set to zero. Every term of the water equation is in kg m$^{-3}$ s$^{-1}$, every term of the energy equation in W m$^{-3}$, and the $\phi$ equation and $R_\delta$ are dimensionless.

$$
\partial_tm_t+\nabla\cdot(S_g\mathbf J)=0,\quad \partial_te_t-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0,\quad R_\phi=0
$$

*Uses:* S1, S3, S4, S5, S6, S9, S12. *Operation:* collect; pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: water ['kilogram / meter ** 3 / second' x3] ; energy ['watt / meter ** 3' x5] ; phi eq ['dimensionless' x4] ; R_delta ['dimensionless', 'dimensionless']

## Result

$$
\Big(S_g-\min(\max(P_m,0),1),\ w-\big(\delta_w+(1-\delta_w)S_g\big),\ \phi_e-\big(\phi-R_\delta(\phi-S_g+\delta_w)+R_\delta(\phi-1+\delta_wS_g)+R_\delta(\delta_w-S_g)\big),\ a_s-\big(\delta_a+(1-\delta_a)\min(\max(1-\phi_e/w,0),1)\big),\ f_{ice}-\phi_e,\ f_{gas}-wa_s,\ m_t-(\rho_if_{ice}+\rho_vf_{gas}),\ C_v-\big(c_i\rho_i\phi_e+C_g(w-\phi_e)+c_r\rho_r(1-w)\big),\ e_t-\big(C_v(T_K-T_0)+L_{sub}\rho_vf_{gas}\big),\ k_v-\big(k_i\phi_e+k_a(w-\phi_e)+k_r(1-w)\big),\ \mathbf J+\tfrac{D_v}{T_K}\big[a_s\nabla(\rho_vT_K)+(1-a_s)\nabla\phi\,G_n\big],\ \partial_tm_t+\nabla\cdot(S_g\mathbf J),\ \partial_te_t-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J),\ w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi),\ F_{wet}-\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+\delta_a^2/W^2},\ \phi|_{t=0}-\min(\max(I_c,0),1),\ \rho_v|_{t=0}-\rho_{v,c},\ T_K|_{t=0}-(T_c+T_{off})\Big)=0
$$

Graded SymPy form:

```
(S_g(x, y, z) - Min(Max(pore_mask(x, y, z), 0), 1), w_wt(x, y, z) - (delta_w + (1 - delta_w)*S_g(x, y, z)), phi_e(x, y, z, t) - (phi(x, y, z, t) - (Min(Max(phi(x, y, z, t) - S_g(x, y, z) + delta_w, 0), delta_w)**2/(2*delta_w) + Max(phi(x, y, z, t) - S_g(x, y, z) + delta_w - delta_w, 0)) + (Min(Max(phi(x, y, z, t) - 1 + delta_w*S_g(x, y, z), 0), delta_w)**2/(2*delta_w) + Max(phi(x, y, z, t) - 1 + delta_w*S_g(x, y, z) - delta_w, 0)) + (Min(Max(delta_w - S_g(x, y, z), 0), delta_w)**2/(2*delta_w) + Max(delta_w - S_g(x, y, z) - delta_w, 0))), a_s(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi_e(x, y, z, t)/w_wt(x, y, z), 0), 1)), f_ice(x, y, z, t) - phi_e(x, y, z, t), f_gas(x, y, z, t) - w_wt(x, y, z)*a_s(x, y, z, t), m_t(x, y, z, t) - (rho_i*f_ice(x, y, z, t) + rho_v(x, y, z, t)*f_gas(x, y, z, t)), C_v(x, y, z, t) - (c_i*rho_i*phi_e(x, y, z, t) + C_g*(w_wt(x, y, z) - phi_e(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z))), e_t(x, y, z, t) - (C_v(x, y, z, t)*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*f_gas(x, y, z, t)), k_v(x, y, z, t) - (k_i*phi_e(x, y, z, t) + k_a*(w_wt(x, y, z) - phi_e(x, y, z, t)) + k_r*(1 - w_wt(x, y, z))), G_n(x, y, z, t) - (Derivative(phi(x, y, z, t), x)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + Derivative(phi(x, y, z, t), y)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + Derivative(phi(x, y, z, t), z)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)))/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2), J_x(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), x)*G_n(x, y, z, t))/T_K(x, y, z, t), J_y(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), y)*G_n(x, y, z, t))/T_K(x, y, z, t), J_z(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), z)*G_n(x, y, z, t))/T_K(x, y, z, t), Derivative(m_t(x, y, z, t), t) + Derivative(S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(S_g(x, y, z)*J_z(x, y, z, t), z), Derivative(e_t(x, y, z, t), t) - (Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) - L_sub*S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) - L_sub*S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) - L_sub*S_g(x, y, z)*J_z(x, y, z, t), z)), F_wet(x, y, z, t) - sqrt(2)*W*cos(theta)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*sqrt(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2), w_wt(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lam_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - (Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x), x) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y), y) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z), z)), phi(x, y, z, 0) - Min(Max(I_c(x, y, z), 0), 1), rho_v(x, y, z, 0) - rho_vc(x, y, z), T_K(x, y, z, 0) - (T_c(x, y, z) + T_off))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floor gas in grains and under ice | $f_{gas}=\delta_w$ in a grain (for every $\phi$) and $f_{gas}\le\delta_a+\tfrac32\delta_w\approx1.2\times10^{-5}$ under ice touching a grain. This is the existing $\delta_w$/$\delta_a$ floor class; it is kept in the result. |
| Ramp width $\delta_w$ of the ice cap | Where $S_g-\delta_w<\phi\le S_g$, $\|\phi_e-\phi\|\le\delta_w/2=5\times10^{-7}$. It is kept. The slope $1/\delta_w$ of $\phi_e'$ may stiffen Newton there; this is untested. |
| Volume excess and naive energy count | $f_{ice}+f_{gas}-w=\delta_af_{ice}\le10^{-5}$ (the known S120 excess). Energy counted with grain $=1-f_{ice}-f_{gas}$ differs from $e_t$ by $\delta_af_{ice}(C_g-c_r\rho_r)(T_K-T_0)$, about 24 J m$^{-3}$ per K of ice, a relative $\sim10^{-5}$ of the sensible term. It is kept. |
| Grain-node values at contact lines | Where the cap is inactive ($\phi_h<S_g-\delta_w$), grain-node values above the fill add $\sum_{\text{grain}}N_A\phi_A\le1-S_g$ to $f_{ice}$. This happens only within $ph/2$ of the wall and within the interface width $W$ of a contact line, so it is $O(phW)$ per unit contact-line length, the same order as the diffuse-interface error. |
| Vapor starvation of the grain-side relaxation | The band holds $(\delta_a+\delta_w)\rho_{vs}ph\approx10^{-18}$ to $10^{-14}$ kg m$^{-2}$ of vapor, which cannot supply $\Delta M=5\times10^{-11}$ kg m$^{-2}$. $G_{lim}$ then slows the rise of the grain-side $\phi$, or nearby pore ice gives up $O(\delta_w)$. Either way the gas made stays at the $\delta_w$ floor (S7). |
| Voxel staircase of the input | $S_g$ reproduces the voxel volume exactly (S2). The staircase of an oblique or curved wall is an $O(h)$ error of the gridded input itself, not of the model. The smoothing adds only $ph^2\kappa_g/24\le7.5\times10^{-10}$ m of shift. |

## Questions

- {'to': 'foreman', 'text': 'Contact angle at extreme angles: with the local indicator, the wall band is fixed by the mesh (equivalent width 4.3 to 5.0e-8 m for p = 2, h = 0.15 um). Carried over by moment equivalence, the S087 contact-angle lower bound (7.4e-8 m at 20 and 160 degrees) is met only for 30 to 150 degrees; at 20 degrees the estimated angle error is about 3 degrees, not 2. The equivalence itself is not derived. Which way should the next step go?', 'options': ['Accept 30-150 degrees as the guaranteed range and state it', 'Re-derive the contact-angle bound for the B-spline wall profile', 'Use a cubic basis for pore_mask (p = 3 gives a 1.5h band)', 'Refine the mesh only for runs with theta < 30 or > 150 degrees']}
- {'to': 'foreman', 'text': 'The back map is exact on T and rho_v everywhere and on phi at every pore node. It is not invertible where the ice cap is active (grain-side phi above the pore indicator), so restarting a run from its own contract output resets grain-node phi to the fill 0. Under ice this changes stored water by at most rho_i delta_w/2 per band volume. At contact lines it can change band ice by up to the grain-node share (S12, neglected item 4). Is this acceptable, given that the tests start from harness states?'}
- {'to': 'foreman', 'text': 'S2 rests on assumption A2: pore_mask is evaluated with the field B-spline basis from control values at the Greville points. If the generated code evaluates it another way (Lagrange interpolation, or nodal values with a different basis), the band width, the zero net shift and the voxel-volume identity must be rechecked. The clamp in S_g keeps 0 <= S_g <= 1 in any case. Please confirm how the aux field is evaluated.'}
- {'to': 'foreman', 'text': 'Conserved energy through the output fractions is exact when the air volume is counted as f_gas - delta_a f_ice (= w - f_ice). If a conservation test counts the grain as 1 - f_ice - f_gas, it will see a drift of delta_a f_ice (C_g - c_r rho_r) dT, about 24 J m^-3 per kelvin per unit ice fraction. Should the output contract state the first definition?'}
- {'to': 'foreman', 'text': "The S134 answers file was not in inputs/; I followed the work order's summary (local from_contract, no initialize entry). The resolution lengths xi_g and ell_s, the parameter c_ext and the functions S_sh, dS_sh, gpsi_n, w_dt, chi_e, N_psi, G_e, F_ex_* and D_e are no longer used and should be removed from the model file. Should the model step do that?"}

