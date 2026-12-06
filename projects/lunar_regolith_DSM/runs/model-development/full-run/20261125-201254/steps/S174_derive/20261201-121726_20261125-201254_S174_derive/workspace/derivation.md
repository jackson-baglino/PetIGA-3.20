# 20261125-201254_S174_derive

Run `20261201-121726_20261125-201254_S174_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> First redesign step (user, 2026-12-01), from the S164 model. Do one operation: derive how the ice field phi behaves inside the grains.  Evidence (critic review): from_contract sets phi to 0 in grains and C1 freezes it there. This leaves a false ice-gas interface in the wall band under each ice-grain contact, which the phi equation opens into a gas layer where the grain indicator is above about 0.7. The S139 argument holds only at t = 0. In the main session, phi extended into the grain along the normal (each grain point takes the pore-side edge value) gave no gas layer and stayed in bounds (brief 12.2).  Derive: (1) a from_contract that extends phi into the grains; (2) a grain-side phi equation that keeps the extension in place over long times and is smooth where ice touches a grain. Show requirements 4.5, 4.6 and 4.8 hold, and that the extension does not change the water or energy counted through the output fractions (4.3).  A one-time initialization computation is allowed (user, 2026-12-01). If you use one, state exactly what it computes, but prefer none. from_contract uses only local quantities, pore_mask and its gradient. Away from grains, keep the equations identical to S107. Do not change phi_e, eps_g or the vapor terms in this step. State any doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi(x,y,z,t)$ | ice phase field (S164 field phi), 1 in ice, 0 in gas, in [0,1] | 1 | 0.5 | introduced |
| $\rho_v(x,y,z,t)$ | vapor density per unit gas volume (S164 field) | $\mathrm{kg\,m^{-3}}$ | 1.7e-06 | introduced |
| $T_K(x,y,z,t)$ | temperature in kelvin (S164 field) | $\mathrm{K}$ | 200 | introduced |
| $P_m(x,y,z)$ | gridded grain geometry input, 1 in pore and 0 in grain, B-spline p=2 from control values in {0,1} | 1 | 1 | introduced |
| $S_g(x,y,z)$ | clamped pore indicator Min(Max(P_m,0),1) (S164) | 1 | 1 | introduced |
| $w(x,y,z)$ | pore storage weight delta_w + (1-delta_w) S_g (S164 w_wt) | 1 | 1 | introduced |
| $\tau_\phi(T_K,\rho_v)$ | phase-field relaxation time tau_S041/Q_s (S164) | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}(T_K,\rho_v,\partial_t\phi)$ | growth limiter of S164: Max(0, eps_v rho_vs/Max(rho_v,rho_fl) - 1) Max(phi_t,0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c(T_K)$ | coupling constant sqrt(2) W/(6 d_0) (S164 lam_c) | 1 | 27 | introduced |
| $U_s(T_K,\rho_v)$ | supersaturation rho_v/rho_vs - 1 (S164) | 1 | 0.001 | introduced |
| $c_g$ | the 30 of g'(phi) = c_g phi^2 (1-phi)^2 (S087) | 1 | 30 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition) | 1 | 0 | introduced |
| $W$ | ice-gas interface width, the resolution length of S164 (W = h_m) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization (S087), 1e-5 | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\epsilon_d$ | new dimensionless coefficient: isotropic grain-side stiffness relative to the normal extension stiffness; value 2.5e-4, bounds 1e-4 to 6.0e-4 (step S15) | 1 | 0.00025 | introduced |
| $\phi_0(x,y,z)$ | initial phi after the one-time grain extension (step S13) | 1 | 1 | introduced |
| $\phi_c(I_c,P_m)$ | S164 from_contract map (local inverse of phi_e), unchanged | 1 | 1 | introduced |
| $I_c$ | contract ice volume fraction at a point | 1 | 0.5 | introduced |
| $\mathbf g$ | gradient of the pore mask, grad P_m | $\mathrm{m^{-1}}$ | 6.7e+06 | introduced |
| $\mathsf P$ | regularized wall-normal projector g g^T/(\|g\|^2 + delta_a^2/W^2) | 1 | 1 | introduced |
| $p$ | normal eigenvalue of P, \|g\|^2/(\|g\|^2 + delta_a^2/W^2) | 1 | 1 | introduced |
| $\mathsf K_g$ | grain-side diffusion tensor W^2 (1-S_g)[P + epsilon_d (I-P)] | $\mathrm{m^{2}}$ | 2.25e-14 | introduced |
| $\mathsf K$ | total phi diffusion tensor W^2 S_g I + K_g (scalar K along the normal in 1D) | $\mathrm{m^{2}}$ | 2.25e-14 | introduced |
| $\mathsf I$ | identity tensor | 1 | 1 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S164 f_dw) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative c_g phi^2 (1-phi)^2 (S164 g_tl) | 1 | 1 | introduced |
| $F_{wet}$ | S164 wetting term sqrt(2) W cos(theta) phi (1-phi) sqrt(\|g\|^2 + S_g^2 delta_a^2/W^2) | 1 | 0.1 | introduced |
| $\phi_e(\phi,S_g)$ | stored ice content (S139/S164 phi_e), unchanged | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice fraction Min(Max(phi_e,0),w) | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction w - f_ice | 1 | 0.5 | introduced |
| $a_s$ | gas share of the pore weight with delta_a floor (S164) | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume (S164) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 (S164) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $m_{out}$ | water per unit volume counted through the output fractions, rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_{out}$ | energy per unit volume counted through the output fractions | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity (S164) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $T_0$ | run temperature in kelvin (S164) | $\mathrm{K}$ | 200 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c$ | value a local from_contract assigns to a grain control under pore ice or gas | 1 | 0 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $\phi_h$ | discrete phi between controls, sum_j N_j phi_j | 1 | 0.5 | introduced |
| $\phi_j$ | B-spline control value of phi at control j | 1 | 0.5 | introduced |
| $u$ | perturbation 1 - phi of an ice layer on a wall | 1 | 0.01 | introduced |
| $V$ | linearized local coefficient 2 S_g + sqrt(2) W cos(theta) \|g\|_reg across the wall | 1 | 1 | introduced |
| $\mu_{min}$ | lowest decay rate of u | $\mathrm{s^{-1}}$ | 0.0087 | introduced |
| $n$ | distance along the wall normal; a, b are the pore and grain ends of the band | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h$ | mesh spacing, h = W = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $M_{jk}$ | Galerkin mass matrix entry int w tau_phi N_j N_k dV | $\mathrm{s\,m^{3}}$ | 1e-19 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 100 | introduced |
| $\Delta\theta$ | estimated contact-angle shift from epsilon_d | 1 | 0.0007 | introduced |
| $\Delta f_{ice}$ | one-time rise of counted ice fraction from the initialization | 1 | 1e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S164 (L3), $P_m$ is evaluated with the field B-spline basis ($p=2$) from control values in $\{0,1\}$. So the wall band is exactly where $\mathbf g=\nabla P_m\ne0$, with $S_g=1$ and $\mathbf g=0$ on its pore side and $S_g=0$, $\mathbf g=0$ on its grain side.
- **A3.** A3: The model is solved by Galerkin IGA with a consistent mass matrix (PetIGA), and grain controls are those whose $P_m$ control value is 0.
- **A4.** A4: As in S164, the storage rates use the chain rule with the clamps inactive, which is exact for $\phi\in[0,1]$.
- **A5.** A5: The 1D tests (S2, S8, S14) take vapor at saturation ($U_s=0$), $h=W$, a flat wall, and pure ice or gas over the wall. Contact lines are not tested in 1D.

## Derivation

### S1. S164 phase-field equation

Starting point: the S164 $\phi$ equation. Its only diffusion is $S_gW^2\nabla\phi$. Deep in a grain ($S_g=0$, $\mathbf g=0$) every term except the storage $\delta_w\tau_\phi(\partial_t\phi+G_{lim})$ vanishes, so the continuous equation freezes $\phi$ there (S152 S10).

$$
R_\phi^{S164}=w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'(\phi)-S_g\lambda_cg'(\phi)U_s-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi)
$$

*Uses:* given. *Operation:* transcription of S164 model.json, equation phi. *Checked by:* none (Transcription; the no-grain reduction of the new equation to this form is checked in S6.)

### S2. Frozen grain phi is not frozen after discretization

In the Galerkin system a deep grain control obeys $\sum_kM_{jk}\partial_t\phi_k=0$. Its mass row couples it to the band controls, so it moves opposite to them. A 1D quadratic-spline test across a wall with S164 and fill 0 reproduces brief 12.2 and 12.3: the deep control goes to $-0.49$ and the pore-side controls overshoot 1 by up to 1%. So the grain side needs its own stiffness, not freezing.

$$
\sum_k M_{jk}\,\partial_t\phi_k=0\ \Rightarrow\ \min_j\phi_j=-0.49,\ \max_j\phi_j=1.009\ (\theta=160^\circ,\ \Delta t=0.05\tau_\phi)
$$

*Uses:* S1, A2, A3, A5. *Operation:* 1D Galerkin IGA simulation of S1 across a flat wall. *Checked by:* `check_s2` in `scratch/check.py`: S164 1D IGA, fill 0, theta=160, dt=0.05 tau: min control -0.4926, max control 1.0088; theta=20, dt=tau: min -0.4926, max 1.000008

### S3. No local from_contract can extend phi; fill 0 is the only safe local value

Let a local map set a grain control to $c$. By partition of unity, in the band $\phi_h=S_g+c(1-S_g)$ under pore ice and $\phi_h=c(1-S_g)$ under pore gas. Under gas this gives false ice $f_{ice}=c(1-S_g)$ wherever $c(1-S_g)<S_g-\delta_w$, so $c=0$ is forced. Under ice any $c\in[0,1]$ leaves $f_{gas}\le\tfrac32\delta_w$. So from_contract keeps the S164 local map, and the extension must come from the equations or a one-time computation.

$$
\phi_h=\begin{cases}S_g+c(1-S_g)&\text{ice}\\ c(1-S_g)&\text{gas}\end{cases},\quad f_{ice}^{gas}=c(1-S_g)\ \Rightarrow\ c=0,\quad f_{gas}^{ice}\le\tfrac32\delta_w
$$

*Uses:* S1, A2. *Operation:* partition of unity of the B-spline basis; evaluation of the unchanged $\phi_e$. *Checked by:* `check_s3` in `scratch/check.py`: ice-side phi_h - (S+c(1-S)) = 0; gas-side phi_h - c(1-S) = 0; f_ice under gas at S_g=0.7 for c=0,0.5,1: [0.0, 0.15, 0.30]; max f_gas under ice over c,S: 1.499e-06 (1.5 delta_w = 1.5e-6)

### S4. Regularized wall-normal projector

The extension that worked in the main session copies the pore-side value along the wall normal. The normal is $\mathbf g/|\mathbf g|$ with $\mathbf g=\nabla P_m$. I regularize it with the same $\delta_a/W$ floor as $N_{pr}$ in S164, so it is smooth and is exactly 0 where $\mathbf g=0$ (pore and deep grain).

$$
\mathsf P=\frac{\mathbf g\mathbf g^T}{|\mathbf g|^2+\delta_a^2/W^2},\quad \mathsf P\mathbf g=p\,\mathbf g,\ p=\frac{|\mathbf g|^2}{|\mathbf g|^2+\delta_a^2/W^2}\in[0,1),\quad \mathsf P\mathbf t=0\ (\mathbf t\perp\mathbf g)
$$

*Uses:* S3, A2. *Operation:* definition; eigen-decomposition. *Checked by:* `check_s5` in `scratch/check.py`: P symmetric: True; P g - p g = [0, 0, 0]; P t = [0, 0, 0]; eigenvalues at |g|=3, delta_a/W=0.1: {900/901: 1, 0: 2}; P(g=0) = 0: True

### S5. Grain-side diffusion tensor

I add a grain-side flux: mainly along the normal (the extension), with a small isotropic part $\epsilon_d$. The isotropic part gives every deep control a stiffness, which removes the S2 mass-coupling drift. The weight $1-S_g$ makes it vanish in the pore. The total tensor is positive definite wherever $S_g<1$ and $\epsilon_d>0$, and equals $W^2\mathsf I$ in the pore.

$$
\mathsf K=W^2S_g\mathsf I+\mathsf K_g,\quad \mathsf K_g=W^2(1-S_g)\big[\mathsf P+\epsilon_d(\mathsf I-\mathsf P)\big],\quad \mathsf K|_{S_g=1}=W^2\mathsf I
$$

*Uses:* S2, S4. *Operation:* definition; positive-definiteness check. *Checked by:* `check_s6` in `scratch/check.py`: K_g + S_g W^2 I at S_g=1 minus W^2 I: [0,...,0]; min eigenvalue over 2000 random states: 2.099e-03 (>0: True)

### S6. New phi equation, identical to S164/S107 away from grains

I replace the S164 flux $S_gW^2\nabla\phi$ by $\mathsf K\nabla\phi$ and change nothing else ($\phi_e$, $\epsilon_g$ and the vapor terms are untouched). With $P_m\equiv1$, $\mathbf g=0$ and $S_g=1$, the residual reduces to the S164 (and S107) form term by term.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot(\mathsf K\nabla\phi)=0
$$

*Uses:* S1, S5. *Operation:* substitution of S5 into the flux of S1. *Checked by:* `check_s7` in `scratch/check.py`: F1_new - F1_S164 at S_g=1: [0, 0, 0]; at S_g=1, grad pore_mask=0: [0, 0, 0]. gen.py: no-grain R_phi equals the S164 residual with S_g=1, w=1.

### S7. Full ice and full gas against a grain are exact steady states

Every local term contains the factor $\phi(1-\phi)$, and a constant $\phi$ has no flux. So $\phi\equiv1$ (ice over the wall, extended into the grain) and $\phi\equiv0$ (gas) give $R_\phi=0$ exactly. Then $f_{gas}=w-\phi_e(1)=0$: no gas layer and no false ice (req. 4.5). In S164 the grain controls held at 0 forbade this state.

$$
R_\phi|_{\phi\equiv1}=R_\phi|_{\phi\equiv0}=0,\qquad f_{gas}|_{\phi=1}=w-\phi_e(1,S_g)=0
$$

*Uses:* S6. *Operation:* substitution $\phi=1$ and $\phi=0$. *Checked by:* `check_s8` in `scratch/check.py`: phi=0: local terms = 0; phi=1: local terms = 0; flux of a constant = 0; f_gas at phi=1 over S_g in [0,1]: 1.1e-16

### S8. The ice-on-wall state is stable for 20 to 160 degrees

I linearize S6 about $\phi=1-u$ along the wall normal with $U_s=0$. This gives $w\tau_\phi\partial_tu=\partial_n(K\partial_nu)-Vu$. The wetting term makes $V$ negative in the band when $\cos\theta<0$. The lowest generalized eigenvalue $\mu_{min}$ stays positive, at least $0.87/\tau_\phi$ at $160^\circ$. The gas-on-wall state is the mirror case $\theta\to180^\circ-\theta$.

$$
w\tau_\phi\partial_tu=\partial_n(K\partial_nu)-Vu,\ V=2S_g+\sqrt2W\cos\theta\sqrt{|\mathbf g|^2+S_g^2\delta_a^2/W^2},\quad \mu_{min}\tau_\phi\ge0.87
$$

*Uses:* S6, S7, A2, A5. *Operation:* linearization and generalized eigenvalue computation (finite differences on the $p=2$ wall profile). *Checked by:* `check_s9` in `scratch/check.py`: lowest decay rate (units 1/tau_phi): {20: 2.0188, 60: 2.0167, 90: 2.0, 120: 1.619, 140: 1.1999, 160: 0.8709}

### S9. Young balance across the wall band is preserved

S135 recovers the contact angle from the normal integral of the $\phi$ equation across the wall band. I integrate the added flux divergence across the band. At the pore end $S_g=1$ and at the grain end $p=0$, so the normal part drops out exactly. Only $\epsilon_dW^2\partial_n\phi$ at the grain end remains, which shifts $\cos\theta$ by an estimated $O(\epsilon_d)$ (req. 4.6; size in S15).

$$
\int_a^b\partial_n\big[W^2(1-S_g)(p+\epsilon_d(1-p))\partial_n\phi\big]dn=\epsilon_dW^2\,\partial_n\phi|_{b},\quad S_g(a)=1,\ p(b)=0
$$

*Uses:* S5, S6, A2. *Operation:* integrate over the band thickness; fundamental theorem of calculus. *Checked by:* `check_s10` in `scratch/check.py`: FTC on a sample profile: 0; band integral of d/dn[normal grain flux] with S(a)=1 (pore end), S(b)=0, p(b)=0 (grain end): W**2*epsilon_d*Derivative(phi(b), b)

### S10. phi stays in [0,1] (req. 4.8)

The local terms factor as $\phi(1-\phi)$ times bounded coefficients. At an interior minimum, $\nabla\phi=0$, so $\nabla\cdot(\mathsf K\nabla\phi)=\mathsf K:\nabla\nabla\phi\ge0$ because both tensors are positive semidefinite. Also $\partial_t\phi+G_{lim}$ has the sign of $\partial_t\phi$ and $w\tau_\phi>0$. So the S135 S10 maximum principle holds for the continuous equation. The water and energy equations are unchanged, so $\rho_v\ge0$ follows as in S152 S13.

$$
\nabla\phi=0:\ \nabla\cdot(\mathsf K\nabla\phi)=\mathsf K:\nabla\nabla\phi\ge0,\quad (S_gf'-S_g\lambda_cg'U_s-F_{wet})|_{\phi\in\{0,1\}}=0\ \Rightarrow\ 0\le\phi\le1
$$

*Uses:* S5, S6. *Operation:* maximum principle at an interior extremum. *Checked by:* `check_s11` in `scratch/check.py`: min tr(K H) over 5000 random psd pairs: 3.658e-01 (>=0); local terms factor phi(1-phi): [2*phi*(phi - 1)*(2*phi - 1), 30*phi**2*(phi - 1)**2, -phi*(phi - 1)]

### S11. Ice does not enter grains

With $\phi\le1$ (S10), the unchanged map gives $f_{ice}=\phi_e\le w$, and $w=\delta_w$ deep in a grain. So an extended $\phi=1$ puts at most $\delta_w$ of ice in a grain (req. 4.5, as L4 of S164).

$$
f_{ice}|_{S_g=0}\le\phi_e(1,0)=\delta_w
$$

*Uses:* S10. *Operation:* evaluation of $\phi_e$ at $\phi=1$, $S_g=0$. *Checked by:* `check_s12` in `scratch/check.py`: f_ice = phi_e(phi=1, S_g=0) = 1.0000000000398164e-06 = delta_w

### S12. Counted water and energy versus stored (req. 4.3)

Water and energy are stored as $m_t$ and $e_t$, and their equations are unchanged and in conservation form, so both totals are conserved exactly whatever $\phi$ does. For every $\phi\in[0,1]$ the clamps are inactive, and the output-counted totals differ from the stored ones by $\delta_a\rho_vf_{ice}$ (times $L_{sub}$). This identity does not depend on the grain-side $\phi$. So the extension adds no drift to the counted water or energy (S164 L6).

$$
m_t-m_{out}=\delta_a\rho_vf_{ice},\qquad e_t-e_{out}=L_{sub}\delta_a\rho_vf_{ice}
$$

*Uses:* S10, A4. *Operation:* algebraic identity with $wa_s=f_{gas}+\delta_af_{ice}$. *Checked by:* `check_s13` in `scratch/check.py`: m_t - m_out = delta_a*f_ice*rho_v; e_t - e_out = L_sub*delta_a*f_ice*rho_v

### S13. One-time initialization: grain extension

By S3, from_contract (unchanged, local) leaves the grain controls at 0. Exactly one linear solve runs before the first step. Pore controls ($P_m$ control value 1) keep their from_contract value. Grain controls ($P_m$ control value 0) solve the Galerkin form of the steady grain operator $\nabla\cdot(\mathsf K_g\nabla\phi_0)=0$, and the result is clipped to $[0,1]$. This is the long-time state that S6 holds in place. It raises counted ice once, by at most $1.5\delta_w$ in the band and $\delta_w$ deep in a grain.

$$
\int\nabla N_j\cdot\mathsf K_g\nabla\phi_0\,dV=0\ (j\in\text{grain}),\quad \phi_{0,k}=\phi_c(I_c,P_m)\ (k\in\text{pore}),\quad \Delta f_{ice}\le\tfrac32\delta_w
$$

*Uses:* S3, S5, S6, S11. *Operation:* definition of the initialization; evaluation of $\phi_e$. *Checked by:* `check_s14` in `scratch/check.py`: init raises stored ice by at most 1.499e-06 in the band (phi: S_g -> 1) and 1.000e-06 deep in a grain (phi: 0 -> 1)

### S14. Discrete test of the new system, with and without initialization

I repeat the S2 test with S6, for a pure-ice contact. No control goes negative, and no gas layer remains. Without S13 the initial build-up overshoots the pore controls by up to 3% at $\Delta t=0.01\tau_\phi$ (about $10^{-4}$ at $\Delta t=\tau_\phi$). With S13 the state starts at rest and stays in $[0,1]$. This is why I use S13.

$$
\text{no init: }\max_j\phi_j\le1.032,\ \min_j\phi_j=0;\qquad\text{init: }\phi_j\in[0,1],\ f_{gas}\le10^{-16}
$$

*Uses:* S6, S13, A3, A5. *Operation:* 1D Galerkin IGA simulation. *Checked by:* `check_s15` in `scratch/check.py`: theta=20 dt=0.01: no init min 0.0000 max 1.0300 | init min 1.0000 max 1.000000; theta=20 dt=1.0: no init max 1.0001 | init 1.000000; theta=160 dt=0.01: no init max 1.0324 | init 1.000000; theta=160 dt=1.0: no init max 1.0001 | init 1.000000; gas 1.1e-16 in all

### S15. Bounds and value of epsilon_d

Lower bound: the deep-grain element relaxation time $\delta_w\tau_\phi h^2/(\epsilon_dW^2)$ must be at most $0.01\tau_\phi$, so S2-type mass coupling decays within a step: $\epsilon_d\ge100\delta_w$. Upper bound (estimate): the S9 residual shifts $\cos\theta$ by about $\epsilon_d$, so the angle error $\epsilon_d/\sin\theta$ must be at most $0.1^\circ$ at $20^\circ$. I take $2.5\times10^{-4}$, near the geometric mean.

$$
10^{-4}=100\delta_w\le\epsilon_d=2.5\times10^{-4}\le0.1^\circ\sin20^\circ=5.97\times10^{-4},\quad \Delta\theta\le0.042^\circ
$$

*Uses:* S2, S9, S14. *Operation:* numeric evaluation of the two bounds. *Checked by:* `check_s16` in `scratch/check.py`: eps_d bounds: 100 delta_w = 1.00e-04 <= eps_d = 2.50e-04 <= 0.1 deg * sin 20 deg = 5.97e-04: True; sqrt(lo*hi) = 2.44e-04; angle shift at 20 deg <= 0.042 deg

### S16. Units of every term

Every term of $R_\phi$ is dimensionless: $\mathsf P$ and $\epsilon_d$ are dimensionless, $\mathsf K$ is in m$^2$, and the divergence of $\mathsf K\nabla\phi$ is dimensionless. $R_0$ is the same grain operator applied to $\phi_0$, so it is dimensionless as well.

$$
[w\tau_\phi\partial_t\phi]=[S_gf']=[F_{wet}]=[\nabla\cdot(\mathsf K\nabla\phi)]=1
$$

*Uses:* S6, S13. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: {'w tau phi_t': 'dimensionless', "S_g f'": 'dimensionless', 'F_wet': 'dimensionless', 'div(W^2 S grad phi)': 'dimensionless', 'div(W^2 P grad phi)': 'dimensionless'}

## Result

$$
R_\phi = w\,\tau_\phi(\partial_t\phi+G_{lim}) + S_g f'(\phi) - S_g\lambda_c g'(\phi)U_s - F_{wet} - \nabla\cdot\Big(W^2\big[S_g\mathsf I+(1-S_g)(\mathsf P+\epsilon_d(\mathsf I-\mathsf P))\big]\nabla\phi\Big)=0,\quad \mathsf P=\frac{\nabla P_m\nabla P_m^{T}}{|\nabla P_m|^2+\delta_a^2/W^2};\qquad R_0=\nabla\cdot\Big(W^2(1-S_g)\big[\mathsf P+\epsilon_d(\mathsf I-\mathsf P)\big]\nabla\phi_0\Big)=0\ \text{on grain controls},\ \phi_0=\phi_c(I_c,P_m)\ \text{on pore controls}
$$

Graded SymPy form:

```
(w_wt(x, y, z)*tau_phi(T_K(x, y, z, t), rho_v(x, y, z, t))*(Derivative(phi(x, y, z, t), t) + G_lim(T_K(x, y, z, t), rho_v(x, y, z, t), Derivative(phi(x, y, z, t), t))) + S_g(x, y, z)*2*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - S_g(x, y, z)*lambda_c(T_K(x, y, z, t))*c_g*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*U_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + S_g(x, y, z)**2*delta_a**2/W**2)**(1/2) - Derivative(W**2*(S_g(x, y, z)*Derivative(phi(x, y, z, t), x) + (1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi(x, y, z, t), x) - Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), x) - Derivative(W**2*(S_g(x, y, z)*Derivative(phi(x, y, z, t), y) + (1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi(x, y, z, t), y) - Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), y) - Derivative(W**2*(S_g(x, y, z)*Derivative(phi(x, y, z, t), z) + (1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi(x, y, z, t), z) - Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), z), Derivative(W**2*((1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi_0(x, y, z), x) - Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), x) + Derivative(W**2*((1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi_0(x, y, z), y) - Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), y) + Derivative(W**2*((1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + epsilon_d*(Derivative(phi_0(x, y, z), z) - Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi_0(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)))), z))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contact-angle shift from the isotropic grain stiffness $\epsilon_d$ (term kept) | Estimated $\Delta\cos\theta\approx\epsilon_d$, which gives $\Delta\theta\le0.042^\circ$ at $20^\circ$. That is small next to the S164 L2 angle error of about $3^\circ$ at $20^\circ$ and $160^\circ$. |
| Curvature of the grain surface in the band integral of S9 (term kept) | $\nabla\cdot(f\mathbf n)$ adds $\kappa f$. Its band integral is $O(\xi_{eq}/R_g)\le4.3\times10^{-8}/2.5\times10^{-6}=1.7\%$ of a flux that is itself 0 at both band ends at steady extension. This is a second-order contact-angle shift. |
| Vapor demand of the extension term in the outer wall band (term kept) | Not included in the S152 S16 bound $c_\phi$. Estimated to add $O(W^2/h^2)\approx1$ to $c_\phi\approx236$ at $20^\circ$ and $160^\circ$. That changes $\epsilon_{lo}$ by about 2%, inside the margin of 1.6. This is an estimate, not a derivation; see questions. |
| Initial counted-ice offset from the one-time initialization | At most $1.5\delta_w$ of local volume in the band and $\delta_w$ in grains, i.e. at most $1.5\rho_i\delta_w=1.4\times10^{-3}$ kg m$^{-3}$. After $t=0$ the counted totals follow the stored totals (S12). |
| Discrete overshoot of B-spline controls (no discrete maximum principle for $p=2$) | With the initialization, none in the 1D test. Without it, up to 3% at $\Delta t=0.01\tau_\phi$ and $10^{-4}$ at $\Delta t=\tau_\phi$. The continuous equations satisfy the bounds exactly (S10). |

## Questions

- {'to': 'foreman', 'text': "I used the one-time initialization the user allowed (S13), although the user prefers none. A local from_contract cannot extend $\\phi$ (S3). Without the initialization, the extension builds up dynamically: in 1D it overshoots up to 3% at small time steps, and each grain must draw $\\delta_w\\rho_i$ of ice from the vapor, about 1000 times the sample's vapor at $-80^\\circ$C. With it, the counted ice rises once by at most $1.5\\delta_w$. Exactly what it computes: hold the pore controls ($P_m$ control 1) at their from_contract values, solve $\\int\\nabla N_j\\cdot\\mathsf K_g\\nabla\\phi_0\\,dV=0$ for every grain control $j$, then clip to $[0,1]$. Confirm this choice, or choose fill 0 without initialization."}
- {'to': 'foreman', 'text': 'The initialization is one linear solve on the grain controls, which the JSON model format cannot express, and no agent writes C. Which script or harness step should run it (for example, a pseudo-time solve of the $\\phi$ equation with the pore controls held fixed)?'}
- {'to': 'foreman', 'text': 'Should the S152 lower bound $\\epsilon_{lo}$ on $\\epsilon_g$ (S152 S16 demand bound) be rederived with the new grain-side flux? My estimate says it changes by about 2%, inside the margin of 1.6, but I have not derived it.'}
- {'to': 'foreman', 'text': 'My checks are 1D across a flat wall with pure ice or gas. A 2D contact-line test (ice cap on a grain, using the initialization) should confirm the contact angle and bounds near the contact line before the model is accepted.'}

