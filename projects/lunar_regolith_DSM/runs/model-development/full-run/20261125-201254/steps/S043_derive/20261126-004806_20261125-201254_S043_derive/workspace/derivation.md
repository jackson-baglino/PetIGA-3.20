# 20261125-201254_S043_derive

Run `20261126-004806_20261125-201254_S043_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Fifth derivation step: add grains to the S039 equations as fixed by S041 and S042. Grains enter only through the known field pore_mask (1 pore, 0 grain, at mesh nodes, with its gradient; brief section 7). No contact angle yet; that is the next step. Using the S031 approach and the checked claims on diffuse-domain and smoothed-boundary methods (S016, S017, S018, S030, S036), derive: (a) no vapor flux into or through grains, with vapor transport only in pore gas; (b) heat conducted and stored in grains, ice and air, each with its own properties; (c) the ice phase field kept out of grains, with no gas layer or spurious phase where ice meets a grain (req. 4.5); (d) exact conservation of water mass and energy (4.3) and the bounds of 4.8, still holding with grains; (e) grains of any shape and number from the gridded input (4.4). If pore_mask is smoothed or any numerical length is added, name it and list its leading errors with their scaling. Its full bounds come later. Give the output-contract volume fractions of ice, gas and grain, and the value inside grains of any field with no meaning there. Cite every claim used. Check each step with a self-contained rerun. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field, field phi(x,y,z,t): 1 in ice, 0 in gas, inside the pore space (S039). Inside grains it has no physical meaning: where psi << delta_w it keeps its initial value, 0 (S12) | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field equal to d(phi)/dt (S031, S039), field phi_t(x,y,z,t); 0 inside grains where psi << delta_w | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | water vapor density in the pore gas, field rho_v(x,y,z,t). Inside grains it has no physical meaning: where psi << delta_w it keeps its initial value (S12) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature, one continuous field T(x,y,z,t) through ice, gas and grain | $\mathrm{K}$ | 200 | introduced |
| $\psi$ | smoothed pore indicator, unknown field psi(x,y,z,t) solving R_psi = 0 (time independent): about 1 in the pore space, about 0 in grains, 1/2 at a flat grain surface | 1 | 1 | introduced |
| $P_m$ | known geometry input pore_mask(x,y,z): 1 in the pore space, 0 in a grain, at the mesh nodes (brief section 7), interpolated by the nonnegative spline basis | 1 | 1 | introduced |
| $\xi_g$ | smoothing length of the grain surface in psi (numerical length added here); psi goes from 0.015 to 0.985 over 7.0 xi_g. Its bounds come later | $\mathrm{m}$ | 5e-07 | introduced |
| $\delta_w$ | dimensionless regularization of the storage weight w in grains (numerical parameter, not a length), after the phi + delta of Li 2009 (claims li_2009-c036, -c070; 1e-6 used there) and the small value of Yu 2012 (claims yu_chen_thornton_2012-c016, -c033: error insensitive below 1e-5) | 1 | 1e-06 | introduced |
| $w$ | storage weight and pore fraction delta_w + (1 - delta_w) psi, in [delta_w, 1] | 1 | 1 | introduced |
| $f_i$ | output-contract ice volume fraction w phi | 1 | 0.4 | introduced |
| $f_g$ | output-contract gas volume fraction w (1 - phi) | 1 | 0.3 | introduced |
| $f_r$ | output-contract grain volume fraction 1 - w | 1 | 0.3 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time, S041 R2 (residual R_6 here) | $\mathrm{s}$ | 2e+04 | introduced |
| $\lambda_c(T)$ | coupling constant, S041 R1 (residual R_5 here) | 1 | 124 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt(2), S041 R3 | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003, S041 R4 | 1 | 0.554 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039: Max(0, eps_v rho_vs(T)/rho_v - 1) Max(phi_t, 0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039: Min(1, rho_v/(eps_v rho_vs(T))) | 1 | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy and Koop 2005 Eq. (7) via S038 (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, Massman 1998 law of S038 (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 7e-07 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of pore air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038, S039) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\rho_r$ | grain (basalt) density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_r$ | grain thermal conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature (ice at T_0 has zero energy), = T_ref of S038 | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient, run condition 1e-4 to 1 | 1 | 0.01 | introduced |
| $C$ | volumetric heat capacity f_i rho_i c_i + f_g C_g + f_r rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | thermal conductivity f_i k_i + f_g k_a + f_r k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\mathbf{J}$ | water flux per unit gas-weighted area of S039 (diffusive plus anti-trapping); the physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $m$ | water mass per unit pore volume rho_i phi + (1 - phi) rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e$ | energy per unit volume C (T - T_0) + L_sub w (1 - phi) rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\mathbf{F}_E$ | energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1 - phi)(1 - 2 phi) (S039) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilting derivative 30 phi^2 (1 - phi)^2 (S039) | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 (S039) | 1 | 0.001 | introduced |
| $d$ | signed distance from a flat grain surface, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $b$ | thickness of a grain (or grain neck) between two pores | $\mathrm{m}$ | 5e-06 | introduced |
| $\kappa_g$ | curvature of the grain surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\mathbf{n}$ | unit normal of the ice surface from ice into gas | 1 | 1 | introduced |
| $\chi$ | curvature of the ice surface, positive where the ice is convex | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $\chi_{ph}$ | phantom curvature d_n ln psi added by the grain weight to the ice-surface curvature | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $\rho_{v,i}$ | gas-side vapor density extrapolated to the ice surface (S041) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $M_{ra}$ | interface-resistance integral of the linear k across a grain-air surface, int[1/k - H(d)/k_a - H(-d)/k_r] dd / xi_g = -3.7532/k_a | $\mathrm{m\,K\,W^{-1}}$ | -187 | introduced |
| $M_{ri}$ | same integral across a grain-ice surface, -0.0776/k_i | $\mathrm{m\,K\,W^{-1}}$ | -0.034 | introduced |
| $\ell_T$ | thickness of the gas layer in a series-conduction example | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_r$ | thickness of the grain layer in a series-conduction example | $\mathrm{m}$ | 1e-05 | introduced |
| $L_p$ | pore or throat width | $\mathrm{m}$ | 1e-05 | introduced |
| $h$ | mesh spacing | $\mathrm{m}$ | 1.6e-07 | introduced |
| $\delta_q$ | relative error of a steady heat flux across grain and air layers in series | 1 | 0.19 | introduced |
| $\Omega$ | closed or periodic computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $\boldsymbol{\nu}$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $\mathcal{M}$ | total water mass in Omega | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal{E}$ | total energy in Omega relative to ice at T_0 | $\mathrm{J}$ | 1e-07 | introduced |
| $H(d)$ | Heaviside step, 1 in the pore (d > 0) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json).
- **A2.** A2: The S039 equations with the S041 coefficients ($\lambda_c$, $\tau_\phi$, $a_{at}=1/\sqrt2$, $a_k$) and the S042 linear conductivity are taken as given in the pore space.
- **A3.** A3: $P_m$ is time independent and, interpolated by the nonnegative spline basis, lies in $[0,1]$; $\psi$ has a natural (zero normal flux) or periodic condition on $\partial\Omega$, whatever the conditions on $T$ and $\rho_v$.
- **A4.** A4: Properties add linearly over the volume fractions ice, gas and grain (claim yu_chen_thornton_2012-c060; linear interpolation as in S039 and S042).
- **A5.** A5: Classical solutions with $0<\phi_0<1$ in the pore and $\rho_v(\cdot,0)\ge0$ (S039 A5).
- **A6.** A6: Grains are fixed, rigid, impermeable to vapor, and conduct and store heat (brief section 2).

## Derivation

### S1. Smoothed pore indicator from pore_mask

A 0/1 mask must be smoothed over several grid points in 2D and 3D (claims yu_chen_thornton_2012-c031, -c103). The domain function can come from an auxiliary equation (claims li_2009-c002, -c037; yu_chen_thornton_2012-c007). I take the simplest one that fits $F_0-\nabla\cdot F_1$: a screened Poisson (Helmholtz) smoothing with length $\xi_g$, natural or periodic on $\partial\Omega$. This settles S031.Q5; the choice of equation is mine.

$$
\psi-\nabla\cdot(\xi_g^2\nabla\psi)=P_m,\qquad \text{flat wall: }\psi=\tfrac12e^{d/\xi_g}\ (d<0),\ \psi=1-\tfrac12e^{-d/\xi_g}\ (d>0)
$$

*Uses:* given, A3. *Operation:* define $\psi$ by a linear elliptic smoothing of $P_m$. *Checked by:* `check_s1` in `scratch/check.py`: S1: grain side psi - xi^2 psi'' - 0 = 0 ; pore side psi - xi^2 psi'' - 1 = 0 ; [psi] at wall = 0 ; [psi'] at wall = 0 ; psi(0) = 1/2 ; pore_mask=1 => psi=1: R_psi = 0

### S2. Properties of the indicator

By the maximum principle for $\psi-\xi_g^2\nabla^2\psi=P_m$ with $0\le P_m\le1$, we get $0\le\psi\le1$. Integrating over $\Omega$ gives the exact pore volume. On a flat wall the excess of $\psi$ over the step vanishes, so the first-order smear cancels. A 2D finite-difference solve on a random voxel mask confirms both properties discretely.

$$
0\le\psi\le1,\quad\int_\Omega\psi\,dV=\int_\Omega P_m\,dV,\quad\int(\psi-H)\,dd=0,\quad\int(\psi-H)\,d\,dd=-\xi_g^2
$$

*Uses:* S1, A3. *Operation:* maximum principle; integrate S1 over $\Omega$; moments of the flat profile. *Checked by:* `check_s2` in `scratch/check.py`: S2: flat-wall net excess int(psi - H) = 0 ; first moment int(psi - H) d = -xi_g**2 ; 2D periodic FD solve (96^2, h=0.164 um, xi=0.5 um): min psi = 1.177e-02, max psi = 0.970786, sum(psi)-sum(mask) = -4.09e-12 (of 4041)

### S3. Weight and output-contract volume fractions

The grain is not a phase. Ice and gas share the pore fraction (claims yu_chen_thornton_2012-c003, -c060). To keep the equations well posed where $\psi\to0$, I use $w=\delta_w+(1-\delta_w)\psi$ (claims li_2009-c036, -c070; yu_chen_thornton_2012-c016, -c064). The three fractions add to 1 and lie in $[0,1]$ for $\psi,\phi\in[0,1]$. These are the output contract.

$$
w=\delta_w+(1-\delta_w)\psi,\quad f_i=w\phi,\quad f_g=w(1-\phi),\quad f_r=1-w,\quad f_i+f_g+f_r=1
$$

*Uses:* S2, A4. *Operation:* define the weight and split it with $h=\phi$ of S039. *Checked by:* `check_s3` in `scratch/check.py`: S3: f_i + f_g + f_r = 1 ; all three in [0,1] on the grid psi,phi in [0,1], delta in {1e-6,1e-3}: True ; w(psi=0) = dl ; w(psi=1) = 1

### S4. Water balance: no flux into or through grains

I multiply the S039 water balance by the domain function, as in the no-flux smoothed-boundary form (claims yu_chen_thornton_2012-c010, -c013, -c050, -c143; li_2009-c005, -c032). The storage is weighted by $w$. The flux is weighted by $\psi$ only, so $\delta_w$ opens no path through grains. Vapor moves only in the pore gas: the diffusive flux carries $\psi(1-\phi)$. With $\partial_t\psi=0$ the product rule gives the vapor form. In the sharp limit the flux into a grain vanishes (claims yu_chen_thornton_2012-c065, -c144). Through a grain of thickness $b$, the conductance relative to a gas gap is $(b/\pi\xi_g)e^{-b/2\xi_g}$.

$$
\partial_t\big[w(\rho_i\phi+(1-\phi)\rho_v)\big]+\nabla\cdot(\psi\mathbf{J})=0\iff w(1-\phi)\partial_t\rho_v=-w(\rho_i-\rho_v)\partial_t\phi-\nabla\cdot(\psi\mathbf{J})
$$

*Uses:* S3, given, A2, A6. *Operation:* weight the storage by $w$ and the flux by $\psi$, then apply the product rule with $\partial_t\psi=0$. *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t[w m] - [w(1-phi) d_t rho_v + w(rho_i-rho_v) d_t phi] = 0 ; b/xi=10: G_slab/G_gap=2.16e-02 (b/(pi xi) e^{-b/2xi}=2.14e-02); b/xi=20: G_slab/G_gap=2.89e-04 (b/(pi xi) e^{-b/2xi}=2.89e-04); b/xi=40: G_slab/G_gap=2.62e-08 (b/(pi xi) e^{-b/2xi}=2.62e-08)

### S5. Energy balance in grain, ice and air

Each phase stores and conducts heat with its own properties, weighted by its fraction from S3. This is the linear interpolation of S039 and S042 (claim kaempfer_plapp_2009-c076 via S039) extended to three domains, $H=\sum\psi_iH_i$ (claim yu_chen_thornton_2012-c060). The energy flux is conduction plus $L_{sub}$ times the water flux of S4. Subtracting $L_{sub}$ times S4 leaves conduction with the latent source $L_{sub}\rho_i\partial_t(w\phi)$. In a grain ($\psi=0$, $\delta_w\to0$) it reduces to $\rho_rc_r\partial_tT=\nabla\cdot(k_r\nabla T)$.

$$
\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big]+\nabla\cdot\big[-k\nabla T+L_{sub}\psi\mathbf{J}\big]=0\ \Rightarrow\ \partial_t\big[C(T-T_0)\big]-L_{sub}\rho_i\partial_t(w\phi)=\nabla\cdot(k\nabla T)
$$

*Uses:* S3, S4, given, A4, A6. *Operation:* local balance $\partial_te+\nabla\cdot\mathbf{F}_E=0$, then subtract $L_{sub}\times$S4. *Checked by:* `check_s5` in `scratch/check.py`: S5: (R_e - L_sub R_m) - [d_t(C(T-T_0)) - L_sub rho_i d_t(w phi) - div(k grad T)] = 0 ; C at psi=0: c_r*rho_r ; k at psi=0: k_r ; k at psi=1: -k_a*phi(x, y, z, t) + k_a + k_i*phi(x, y, z, t)

### S6. Phase-field equation with grains

Following the smoothed-boundary Allen-Cahn equation (claims yu_chen_thornton_2012-c022, -c083), I multiply the S039 phase-field equation by the domain function. The gradient, double-well and tilt terms carry $\psi$; the relaxation term carries $w\ge\delta_w$, so the equation never degenerates. No wall-energy term is added (no contact angle yet). Dividing by $\psi$ shows the grain enters only through $\nabla\ln\psi\cdot\nabla\phi$. Weighting the time term with $w$ rather than $\psi$ is my construction.

$$
w\tau_\phi(\phi_t+G_{lim})=\nabla\cdot(\psi W^2\nabla\phi)-\psi f'(\phi)+\psi\lambda_c g'(\phi)U\iff\frac{w}{\psi}\tau_\phi(\phi_t+G_{lim})=W^2\big(\nabla^2\phi+\nabla\ln\psi\cdot\nabla\phi\big)-f'+\lambda_cg'U
$$

*Uses:* S3, given. *Operation:* multiply the S039 driving force by $\psi$ and the relaxation term by $w$. *Checked by:* `check_s6` in `scratch/check.py`: S6: div(psi grad phi)/psi - [lap phi + grad(ln psi).grad phi] = 0

### S7. Grain-free limit equals S039

With no grains, $P_m\equiv1$ gives $\psi\equiv1$ and $w\equiv1$. All four equations then equal S039 term for term. So the grain-free reference tests and the S041/S042 thin-interface results are untouched. I parsed the S039 result string and subtracted it from mine.

$$
P_m\equiv1\Rightarrow\psi\equiv1,\ w\equiv1\Rightarrow(R_1,R_2,R_3,R_4)=(R_1,R_2,R_3,R_4)_{S039}
$$

*Uses:* S1, S4, S5, S6. *Operation:* substitute $\psi=1$, $P_m=1$. *Checked by:* `check_s7` in `scratch/check.py`: S7: psi=1 (no grains): my (R_phit, R_phi, R_m, R_e) minus S039 (R1..R4): [0, 0, 0, 0] ; R_psi at psi=1, pore_mask=1: 0

### S8. Exact conservation of water and energy

S4 and S5 are pure divergence laws for any $\psi$, $\delta_w$, $\phi$-equation and limiter. Integrating over $\Omega$ leaves boundary fluxes, which vanish on closed boundaries and cancel on periodic ones (requirement 4.3). The conserved water is $\int wm$, whose grain part is $\delta_w$-small.

$$
\frac{d\mathcal{M}}{dt}=\frac{d}{dt}\int_\Omega w\,m\,dV=-\oint_{\partial\Omega}\psi\mathbf{J}\cdot\boldsymbol{\nu}\,dA=0,\qquad\frac{d\mathcal{E}}{dt}=\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf{F}_E\cdot\boldsymbol{\nu}\,dA=0
$$

*Uses:* S4, S5. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s8` in `scratch/check.py`: S8: int_0^ell d_x(psi J) dx = -Fm(0) + Fm(ell) ; closed ends example: int d_x(psi J) = 1.78e-15

### S9. Bounds of requirement 4.8 with grains

At a first point where $\phi=1$ or $0$ with $\nabla\phi=0$, the reaction terms vanish and $\nabla\psi\cdot\nabla\phi=0$, so the S039 S8 argument holds with $w>0$. At a first zero of $\rho_v$, $\nabla\cdot(\psi\mathbf{J}_d)=-\psi D_v(1-\phi)\nabla^2\rho_v\le0$, the anti-trapping term vanishes, and $\sigma_v=0$ forbids growth, so S039 S9 holds with the factor $w(1-\phi)>0$. With S2 and S3, every fraction stays in $[0,1]$.

$$
R_2\big|_{\phi\in\{0,1\},\nabla\phi=0}=w\tau_\phi(\phi_t+G_{lim})-\psi W^2\nabla^2\phi,\quad w(1-\phi)\partial_t\rho_v\big|_{\rho_v=0}=-\rho_iw\partial_t\phi+\psi D_v(1-\phi)\nabla^2\rho_v\ge0
$$

*Uses:* S2, S3, S4, S6, A5. *Operation:* evaluate S6 at $\phi\in\{0,1\}$ and S4 at $\rho_v=0$ (first-touch arguments). *Checked by:* `check_s9` in `scratch/check.py`: S9: R_phi at phi=1, grad phi=0: -W**2*lap*psi(x, y, z, t) + (delta_w - (delta_w - 1)*psi(x, y, z, t))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t)) ; at phi=0: (same) ; div(psi J_d) at rho_v=0, grad rho_v=0 equals -psi D_v (1-phi) lap rho_v: True

### S10. Ice-surface condition near a grain

In the inner normal coordinate of S041 S4, the weighted operator adds $\partial_n\ln\psi$ to the curvature, and S6 shows the relaxation time is scaled by $w/\psi$. Carrying both through S041 S10 to S12 gives Gibbs-Thomson with a phantom curvature $\chi_{ph}=\partial_n\ln\psi$ and the kinetic coefficient scaled by $w/\psi$. In the pore, $\chi_{ph}=1/(\xi_g(2e^{d/\xi_g}-1))$; this is the leading-order term when $\partial_n\ln\psi$ is nearly constant across $W$. At a contact line the surface is normal to the wall, so $\mathbf{n}\cdot\nabla\psi=0$ and $\chi_{ph}=0$: the angle is $90^\circ$, Yu's Eq. (20) with $\cos\theta=0$ (claim yu_chen_thornton_2012-c021).

$$
\rho_{v,i}=\rho_{vs}(T)\big[1+d_0(\chi+\chi_{ph})\big]+\rho_i\beta_{sub}\frac{w}{\psi}v_n+\dots,\qquad\chi_{ph}=\partial_n\ln\psi
$$

*Uses:* S6, given. *Operation:* inner expansion of S6 with a weight $e^{g_lr}$ in the frame of S041 S4, then substitution into S041 S10. *Checked by:* `check_s10` in `scratch/check.py`: S10: (1/(A psi)) d_r(A psi F') - [F'' + (chi/A + d_r ln psi) F'] = 0 ; at r=0 the curvature term is chi + d_r ln psi

### S11. No gas layer where ice meets a grain

First, $\phi\equiv1$ next to a grain solves S6 exactly for any $\psi$, so no term lowers $\phi$ at a grain. Second, for a gas gap between ice and a grain, $\mathbf{n}$ points toward the grain and $\chi_{ph}<0$: the ice behaves as if concave and grows into the gap. A 1D relaxation at $U=0$ shrinks a 1.5 $\mu$m gap to $10^{-2}$ $\mu$m of gas content (requirement 4.5). The grain is not a phase and $f_i+f_g+f_r=1$, so no spurious phase can appear.

$$
R_2\big|_{\phi\equiv1,\phi_t=0}=0\ \forall\psi,\qquad\chi_{ph}\big|_{\text{gas gap}}=-\frac{1}{\xi_g(2e^{d/\xi_g}-1)}<0
$$

*Uses:* S6, S10, S3. *Operation:* substitute $\phi\equiv1$ into S6; sign of $\chi_{ph}$; 1D relaxation of S6. *Checked by:* `check_s11` in `scratch/check.py`: S11: R_phi with phi=1 (ice next to a grain, any psi): 0 ; phantom curvature d_n ln psi on pore side = 1/(xi_g*(2*exp(d/xi_g) - 1)) (at wall: 1/xi_g ) ; 1D relaxation grain|gas 1.5um|ice (W=0.7, xi=0.5 um, U=0): gas content int w(1-phi) from 1.561 um to 1.038e-02 um; max gas fraction where psi>0.01: 3.22e-03

### S12. Ice kept out of grains; values inside grains

The ice fraction is $f_i=w\phi\le w$, which is $\delta_w$ deep in a grain and at most the tail of $\psi$ near it (claim yu_chen_thornton_2012-c013 for the no-flux form). By S6 and S4, $\phi$ and $\rho_v$ change at the rate factor $\psi/w$, so where $\psi\ll\delta_w$ they keep their initial values. I state those values as $\phi=0$, $\phi_t=0$ and $\rho_v=\rho_v(t=0)$, with no physical meaning; $T$ and $\psi$ are physical everywhere. With $\delta_w=10^{-6}$ the field freezes beyond about $20\xi_g$ inside a grain. The 1D run also shows a side effect: a 1.5 $\mu$m ice film on a grain at $U=0$ disappears ($\chi_{ph}>0$ there).

$$
f_i=w\phi\le w,\qquad\partial_t\phi\propto\frac{\psi}{w}\to0\ (\psi\ll\delta_w):\ \phi=0,\ \phi_t=0,\ \rho_v=\rho_v\big|_{t=0}\ \text{in grains}
$$

*Uses:* S3, S4, S6, S10. *Operation:* evaluate the rate factor $\psi/w$ inside a grain; 1D relaxation of an ice film. *Checked by:* `check_s12` in `scratch/check.py`: S12: rate factor psi/w inside a grain: delta=1e-06, d=3xi: psi/w=1.00e+00; delta=1e-06, d=7xi: psi/w=9.98e-01; delta=1e-06, d=14xi: psi/w=2.94e-01; delta=1e-06, d=20xi: psi/w=1.03e-03; delta=0.001, d=3xi: psi/w=9.62e-01; delta=0.001, d=7xi: psi/w=3.13e-01; delta=0.001, d=14xi: psi/w=4.16e-04; delta=0.001, d=20xi: psi/w=1.03e-06 ; 1D relaxation grain|ice film 1.5um|gas (U=0): ice content int w phi from ~1.75 um to 1.508e-06 um

### S13. Leading errors of xi_g and delta_w, with their scaling

Error grows with the smoothing width (claims yu_chen_thornton_2012-c034, -c062, -c137), so I list each leading term. (a) Wall transport: the first-order excess vanishes (S2), leaving $-\kappa_g\xi_g^2$. (b) The surface of a disk grain shifts by $\xi_g^2\kappa_g/2$. (c) Leak through grains or necks of thickness $b$. (d) Heat across grain-air surfaces: interface resistance $\xi_gM_{ra}$ with $k_aM_{ra}=-3.75$, giving $\delta_q\approx3.75\xi_g/\ell_T$ when air dominates. (e) Phantom curvature up to $1/\xi_g$. (f) Kinetics scaled by $w/\psi$. (g) Voxel steps damped by $1/(1+(\pi\xi_g/h)^2)$. (h) $O(\delta_w)$ storage. Features below $\xi_g$ are smoothed out (claims yu_chen_thornton_2012-c057, -c134); resolve $\xi_g$ with 3 to 5 points (claims -c063, -c139).

$$
\frac{\delta G}{G}\sim\frac{\kappa_g\xi_g^2}{L_p},\ \Delta_{surf}=\frac{\xi_g^2\kappa_g}{2},\ \frac{G_{leak}}{G_{gap}}=\frac{b}{\pi\xi_g}e^{-b/2\xi_g},\ \delta_q=\frac{-\xi_gM_{ra}}{\ell_r/k_r+\ell_T/k_a},\ d_0|\chi_{ph}|\le\frac{d_0}{\xi_g}e^{-d/\xi_g}\cdot2,\ \frac{w}{\psi}-1=\frac{\delta_w(1-\psi)}{\psi}
$$

*Uses:* S2, S4, S5, S10, S12. *Operation:* moments of the flat and disk profiles; quadrature of the conductivity excess. *Checked by:* `check_s13` in `scratch/check.py`: S13: (a) wall conductance excess = -kappa*xi_g**2 ; (b) disk grain psi(R)-1/2 and R/xi*(psi(R)-1/2): ['R/xi=10: 2.5097e-02, 0.2510', 'R/xi=20: 1.2512e-02, 0.2502', 'R/xi=40: 6.2515e-03, 0.2501'] ; (c) M_ra*k_a = -3.7532, M_ri*k_i = -0.0776 (M in units 1/k times xi); series 10um grain + 10um air, xi=0.5um: dq/q = 0.1855 ; (d) d0/xi at 193 K, xi=0.5 um: 2.66e-03 ; (e) voxel-scale transfer at h=0.164 um, xi=0.5 um: 1.078e-02

### S14. Units

Every term of $R_\psi$ and $R_2$ is dimensionless, every term of $R_3$ is in kg m$^{-3}$ s$^{-1}$, and every term of $R_4$ (grain storage, latent storage, conduction, latent flux) is in W m$^{-3}$. $\psi$, $w$ and $\delta_w$ are dimensionless, so the weights change no units.

$$
[R_\psi]=[R_2]=1,\quad[R_3]=\mathrm{kg\,m^{-3}\,s^{-1}},\quad[R_4]=\mathrm{W\,m^{-3}}
$$

*Uses:* S1, S4, S5, S6. *Operation:* pint unit evaluation of every term. *Checked by:* `check_s14` in `scratch/check.py`: S14: R_psi: dimensionless; R_phi: dimensionless; R_m: kilogram / meter ** 3 / second; R_e: kilogram / meter / second ** 3

### S15. Collected equations with grains

This collects S1, S6, S4 and S5 with the S041 parameter relations (S042 keeps the linear conductivity) as residuals for the fields $\psi,\phi_t,\phi,\rho_v,T$, each in the form $F_0-\nabla\cdot F_1$. I parsed the result string and compared it with the symbolic build. The only difference is a float rounding of $\sqrt{2\pi}$ in $R_6$, at $6\times10^{-16}$ relative.

$$
(R_\psi,R_1,R_2,R_3,R_4,R_5,R_6,R_7,R_8)=0
$$

*Uses:* S1, S4, S5, S6, given. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 9 ; parsed minus built: [0, 0, 0, 0, 0, 0, 6.1e-16*(...), 0, 0] ; forbidden tokens: [] ; chars 4583

## Result

$$
\begin{aligned}&R_\psi=\psi-P_m-\nabla\cdot(\xi_g^2\nabla\psi)=0,\qquad R_1=\phi_t-\partial_t\phi=0,\\&R_2=w\,\tau_\phi(T)\big(\phi_t+G_{lim}(\phi_t,\rho_v,T)\big)-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\,\lambda_c(T)\,g'(\phi)\Big(\frac{\rho_v}{\rho_{vs}(T)}-1\Big)=0,\\&R_3=\partial_t\big[w\big(\rho_i\phi+(1-\phi)\rho_v\big)\big]+\nabla\cdot(\psi\mathbf{J})=0,\quad\mathbf{J}=-\frac{D_v(T)(1-\phi)}{T}\nabla(\rho_vT)+\sigma_v\,a_{at}W(\rho_i-\rho_v)\,\phi_t\frac{\nabla\phi}{|\nabla\phi|},\\&R_4=\partial_t\big[C(T-T_0)+L_{sub}\,w(1-\phi)\rho_v\big]+\nabla\cdot\big[-k\nabla T+L_{sub}\psi\mathbf{J}\big]=0,\\&w=\delta_w+(1-\delta_w)\psi,\ f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ C=f_i\rho_ic_i+f_gC_g+f_r\rho_rc_r,\ k=f_ik_i+f_gk_a+f_rk_r,\\&R_5=\lambda_c-\frac{\sqrt2\,W\rho_ik_BT}{6\gamma_{iv}m_w}=0,\ R_6=\tau_\phi-\frac{W^2\rho_ik_BT}{\rho_{vs}\gamma_{iv}m_w}\Big[\rho_i\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]=0,\ R_7=a_{at}-\tfrac{1}{\sqrt2}=0,\ R_8=a_k-0.5539003=0\end{aligned}
$$

Graded SymPy form:

```
(-pore_mask(x, y, z) + psi(x, y, z, t) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), x), x) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), y), y) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), z), z), phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), 2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*phi(x, y, z, t)*psi(x, y, z, t) - 30*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1)*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*psi(x, y, z, t) + (delta_w + (1 - delta_w)*psi(x, y, z, t))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t)) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), z), z), Derivative((delta_w + (1 - delta_w)*psi(x, y, z, t))*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t), x) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t), y) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t), z), Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), x), x) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), y), y) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), z), z) + Derivative(L_sub*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t))*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) + c_i*rho_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1)), t), -2**(1/2)*W*k_B*rho_i*T(x, y, z, t)/(6*gamma_iv*m_w) + lam_c(T(x, y, z, t)), -W**2*k_B*rho_i*(W*a_k*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) + 2.506628274631*m_w**(1/2)*rho_i*(T(x, y, z, t)**(-1))**(1/2)/(alpha_c*k_B**(1/2)))*T(x, y, z, t)/(gamma_iv*m_w*rho_vs(T(x, y, z, t))) + tau_phi(T(x, y, z, t)), a_at - 2**(1/2)/2, a_k - 0.5539003)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Wetting (contact angle other than $90^\circ$) | Out of scope by the work order (next step). The present equations impose $\mathbf{n}\cdot\nabla\psi=0$ at contact lines, which is $90^\circ$ (S10). |
| Kept, not dropped: heat-flux error across grain-air surfaces | It is in the result as the linear $k$. Size: $\delta_q\approx3.75\,\xi_g/\ell_T$ when air dominates, 19% for 10 $\mu$m of grain plus 10 $\mu$m of air at $\xi_g=0.5\,\mu$m, and about 2% at $\ell_T=100\,\mu$m. Across grain-ice surfaces it is only $0.078\,\xi_g/k_i$ per unit area. It is linear in $\xi_g$ and must enter the bounds. |
| Kept: phantom curvature $\chi_{ph}=\partial_n\ln\psi$ near grains | It shifts Gibbs-Thomson by $d_0\chi_{ph}$, up to $d_0/\xi_g=2.7\times10^{-3}$ at the wall ($193$ K, $\xi_g=0.5\,\mu$m), compared with $d_0\chi=2.7\times10^{-4}$ for a 5 $\mu$m ice radius. It decays as $e^{-d/\xi_g}$. It closes gas gaps, which is wanted, but it also removes ice films thinner than a few $\xi_g$ (S12). |
| Kept: leak of vapor and heat-flux shortcut through thin grains and necks | $(b/\pi\xi_g)e^{-b/2\xi_g}$: 2% at $b=10\xi_g$ and $3\times10^{-4}$ at $b=20\xi_g$. For the smallest 5 $\mu$m grains this needs $\xi_g\lesssim0.25\,\mu$m. |
| Kept: second-order smear at curved grain surfaces | The flat first-order excess vanishes exactly (S2). The tangential conductance error is $\kappa_g\xi_g^2/L_p$, about $2.5\times10^{-3}$ at $\xi_g=0.5\,\mu$m, $R_g=10\,\mu$m, $L_p=10\,\mu$m. The surface shift is $\xi_g^2\kappa_g/2=12.5$ nm. Total pore volume is exact. |
| Kept: $\delta_w$ storage in grains and kinetic-coefficient scaling $w/\psi$ | Relative changes are $O(\delta_w/\psi)$: below $10^{-4}$ wherever $\psi>10^{-2}$ with $\delta_w=10^{-6}$. Stored water in grains is $\delta_w\rho_v$ or $\delta_w\rho_i$ per grain volume, at most $10^{-6}$ relative. |
| Voxel staircase of the gridded mask | It is damped by $1/(1+(\pi\xi_g/h)^2)=1.1\times10^{-2}$ at $h=0.164\,\mu$m, $\xi_g=0.5\,\mu$m, scaling as $(h/\pi\xi_g)^2$. |
| Errors carried over from S038, S039, S041 and S042 | Stefan flow ($\le0.6\%$), vapor heat capacity, surface energy in the energy balance ($8\times10^{-4}$), the S042 ice-air jump ($3.3W/\ell_T$), and the thin-interface $O(W^2\chi^2)$ and coupling limits. All unchanged in the pore by S7. |

## Questions

- {'to': 'foreman', 'text': 'S031.Q5 was left open. I chose to build psi inside the model by the Helmholtz smoothing psi - div(xi_g^2 grad psi) = pore_mask, with psi as an unknown field (natural or periodic boundary). It keeps psi in [0,1], conserves pore volume exactly, and gives psi = 1 with no grains. No checked claim uses this particular equation; Li 2009 and Yu 2012 only say an auxiliary equation may be used. The alternative is a pre-smoothed tanh of the signed distance (claim yu_chen_thornton_2012-c044), which needs a distance function outside the model format. Please confirm.'}
- {'to': 'foreman', 'text': 'The weights are my construction. Storage terms use w = delta_w + (1 - delta_w) psi, and fluxes and phase-field reaction terms use psi alone. Li 2009 adds delta everywhere, which would let vapor leak through grains at O(delta). With my choice, phi and rho_v freeze inside grains (rate factor psi/w). Is this acceptable, with delta_w = 1e-6 (Li) or at most 1e-5 (Yu)?'}
- {'to': 'foreman', 'text': "The linear conductivity across grain-air surfaces gives a heat-flux error of about 3.75 xi_g/ell_T (19% at xi_g = 0.5 um and 10 um layers). This is the same problem as S042's 3.3 W/ell_T at ice-air surfaces. The transport-through-grains tests (layered heat) will be sensitive to it. Should the bounds step limit xi_g by it, or should a reader step look for a jump-free conductivity interpolation for diffuse domains?"}
- {'to': 'foreman', 'text': "The grain weight adds a phantom curvature d_n ln psi (up to 1/xi_g, range xi_g) to ice surfaces near a grain. It closes gas gaps (no gas layer, req. 4.5) but also makes ice films thinner than a few xi_g sublimate. The contact-angle step will add Yu's cos(theta)\|grad psi\| term. It should check how that term interacts with this effect for theta far from 90 degrees."}
- {'to': 'foreman', 'text': 'For the initial-state step: inside grains I state phi = 0, phi_t = 0 and rho_v = its initial value (suggested rho_vs(T) at t = 0); these have no physical meaning. In the pore, phi_0 = f_ice/w maps the gridded ice fraction. Should the gridded ice fraction be read per total volume (so phi_0 = f_ice/w) or per pore volume?'}

