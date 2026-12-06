# 20261125-201254_S039_derive

Run `20261125-234845_20261125-201254_S039_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Second derivation step. Use the approach chosen in S031 and the sharp-interface problem from S038. Write the diffuse-interface equations for the ice and vapor region with no grains yet: the evolution equation for the ice phase field, the water-mass equation and the energy equation. Write each conserved quantity per unit volume in conservation form, so that its flux is the physical flux. Define the energy variable with the reference temperature T_0 confirmed in S037.Q3. Keep the full mole-fraction form of the vapor flux from S037.Q2. Show that total water mass and total energy are conserved exactly by these continuous equations (requirement 4.3). Show that the ice fraction stays within its bounds and that the vapor density stays non-negative (requirement 4.8). Leave the coupling and kinetic coefficients as named symbols. They are fixed in the next step, the thin-interface analysis against S038. State every interpolation function you choose and cite the checked claim behind it. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q). Do not treat grains yet.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field, field phi(x,y,z,t): 1 in ice, 0 in gas; the local ice volume fraction is h(phi)=phi and the gas fraction 1-phi (no grains yet) | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field equal to the time derivative of phi (S031 choice), field phi_t(x,y,z,t) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | water vapor mass density in the pore gas, field rho_v(x,y,z,t); it has no physical meaning where phi=1 | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature, one continuous field T(x,y,z,t) through ice and gas | $\mathrm{K}$ | 200 | introduced |
| $T_0$ | reference temperature of the energy variable: ice at T_0 has zero energy; taken equal to T_ref of S038 (the run temperature), per S037.Q3 as reported in S038 | $\mathrm{K}$ | 200 | introduced |
| $W$ | width of the diffuse ice-gas interface (numerical length, S031); its bounds come in a later step | $\mathrm{m}$ | 7e-07 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time (kinetic coefficient), left as a named function of the local temperature; fixed by the thin-interface analysis against S038 | $\mathrm{s}$ | 1e-05 | introduced |
| $\lambda_c(T)$ | dimensionless coupling constant between the phase field and the supersaturation, left as a named function of the local temperature; fixed by the thin-interface analysis against S038 | 1 | 500 | introduced |
| $a_{at}$ | anti-trapping coefficient (sign and size), left as a named constant; fixed by the thin-interface analysis (Karma and Echebarria give 1/(2 sqrt 2) for the one-sided alloy; claims karma_2001_01ba-c011, echebarria_2004_5e35-c147) | 1 | 0.35 | introduced |
| $\epsilon_v$ | dimensionless threshold of the positivity limiter: the limiter acts only where rho_v < eps_v rho_vs(T) (numerical parameter, not a length; suggested at most 1e-3) | 1 | 0.001 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor, sigma_v = Min(1, rho_v/(eps_v rho_vs(T))); equals 1 wherever rho_v >= eps_v rho_vs | 1 | 1 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth-limiter term, G_lim = Max(0, eps_v rho_vs(T)/rho_v - 1) * Max(phi_t, 0) = (1/sigma_v - 1) Max(phi_t, 0); zero wherever rho_v >= eps_v rho_vs or phi_t <= 0 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, m_w p_ice(T)/(k_B T) with Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001, S038 step S10) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, Massman 1998 law of S038 step S10 (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $C_g$ | volumetric heat capacity of the pore air, p_gas M_a c_a/(N_A k_B T_0) (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of pore air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $m_w$ | mass of a water molecule (parameters.json), used only in the flux identity of S4 | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json), used only in the flux identity of S4 | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $p_{gas}$ | pore gas pressure, uniform (parameters.json) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $x_v$ | mole fraction of water vapor, rho_v k_B T/(m_w p_gas) (S038) | 1 | 5e-07 | introduced |
| $c_n$ | number density of the pore gas, p_gas/(k_B T) (S038) | $\mathrm{m^{-3}}$ | 3.7e+25 | introduced |
| $h(\phi)$ | ice volume-fraction interpolation, h = phi | 1 | 0.5 | introduced |
| $q(\phi)$ | gas fraction and vapor-diffusivity interpolation, q = 1 - phi | 1 | 0.5 | introduced |
| $f(\phi)$ | double-well potential phi^2 (1-phi)^2 | 1 | 0.06 | introduced |
| $g(\phi)$ | tilting function phi^3 (10 - 15 phi + 6 phi^2), g' = 30 phi^2 (1-phi)^2 | 1 | 0.5 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 | 1 | 0.001 | introduced |
| $A$ | phase-field driving force W^2 lap(phi) - f'(phi) + lam_c g'(phi) U | 1 | 0.01 | introduced |
| $k(\phi)$ | interpolated conductivity phi k_i + (1-phi) k_a | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C(\phi)$ | interpolated volumetric heat capacity phi rho_i c_i + (1-phi) C_g | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9e+05 | introduced |
| $m$ | water mass per unit volume, rho_i phi + (1-phi) rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e$ | energy per unit volume relative to ice at T_0, C(phi)(T-T_0) + L_sub (1-phi) rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\mathbf{J}_d$ | diffusive vapor mass flux -(D_v(T)(1-phi)/T) grad(rho_v T) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{J}_{at}$ | anti-trapping water mass flux sigma_v a_at W (rho_i - rho_v) phi_t grad(phi)/\|grad(phi)\| | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{J}$ | total water mass flux J_d + J_at | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{F}_E$ | energy flux -k(phi) grad T + L_sub J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\tau_{eff}$ | effective relaxation time: tau_phi for phi_t <= 0, tau_phi/sigma_v for phi_t > 0 | $\mathrm{s}$ | 1e-05 | introduced |
| $\Omega$ | closed or periodic computational domain, with outward unit normal nu on its boundary | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $\boldsymbol{\nu}$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $\mathcal{M}$ | total water mass in Omega | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal{E}$ | total energy in Omega relative to ice at T_0 | $\mathrm{J}$ | 1e-07 | introduced |
| $\phi_E$ | phase field of Echebarria et al. and Karma, 2 phi - 1 (+1 solid, -1 liquid), used only to transcribe their functions | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p_{gas}=101325$ Pa, uniform in the pores; $T$ from $-80$ to $0\,^{\circ}$C with differences of order 1 K (task.json).
- **A2.** A2: The bulk physics of S038 hold: vapor moves only by molecular diffusion with the full mole-fraction flux $-(D_v/T)\nabla(\rho_vT)$, ice does not move, $C_g$ is constant, the vapor's own heat capacity is not included, and $T$ is continuous.
- **A3.** A3: The energy reference is ice at $T_0$, with $T_0$ equal to S038's $T_{ref}$ (S037.Q3 as applied in S038).
- **A4.** A4: Inside the diffuse interface, the volume fractions are $h=\phi$ (ice) and $1-\phi$ (gas), and every flux of water is a vapor flux, so it carries $L_{sub}$.
- **A5.** A5: The initial data satisfy $0<\phi_0<1$ and $\rho_v(\cdot,0)\ge0$, and solutions are classical (smooth enough for the maximum-principle arguments of S8 and S9).

## Derivation

### S1. Interpolation and potential functions

The chosen approach (S031) is the one-sided quantitative phase field, so I take its simplest published choices and rewrite them for $\phi\in[0,1]$ with $\phi_E=2\phi-1$. For the ice fraction I take $h=\phi$ and for the gas diffusivity $q=1-\phi$ (claims echebarria_2004_5e35-c147 and karma_2001_01ba-c011). The double well follows claim kaempfer_plapp_2009-c023, the tilting function follows claim echebarria_2004_5e35-c024, and linear interpolation of $k$ and $C$ follows claim kaempfer_plapp_2009-c076.

$$
h(\phi)=\phi,\ q(\phi)=1-\phi,\ f(\phi)=\phi^2(1-\phi)^2,\ g(\phi)=\phi^3(10-15\phi+6\phi^2),\ g'(\phi)=30\phi^2(1-\phi)^2,\ k(\phi)=\phi k_i+(1-\phi)k_a,\ C(\phi)=\phi\rho_ic_i+(1-\phi)C_g
$$

*Uses:* given. *Operation:* transcription of the published functions under $\phi_E=2\phi-1$. *Checked by:* `check_s1` in `scratch/check.py`: S1: h(0),h(1),q(0),q(1) = 0 1 1 0 ; g' = 30*p**2*(p - 1)**2 ; f' = 2*p*(p - 1)*(2*p - 1) ; g(0),g(1) = 0 1 ; all transcriptions: True

### S2. Driving force of the ice phase field

Following the Allen-Cahn form of claim kaempfer_plapp_2009-c023, the driving force combines interface stiffness, the double well and a tilt proportional to the supersaturation $U=\rho_v/\rho_{vs}(T)-1$. Both $\rho_{vs}$ and $\lambda_c$ are evaluated at the local $T$. The coupling $\lambda_c$ is left as a named symbol for the thin-interface step.

$$
A=W^2\nabla^2\phi-f'(\phi)+\lambda_c(T)\,g'(\phi)\,U=W^2\nabla^2\phi+2\phi(1-\phi)(2\phi-1)+30\lambda_c(T)\phi^2(1-\phi)^2\Big(\frac{\rho_v}{\rho_{vs}(T)}-1\Big)
$$

*Uses:* S1. *Operation:* substitute the S1 functions into the Allen-Cahn driving force. *Checked by:* `check_s2` in `scratch/check.py`: S2: tau*phi_t -> dimensionless ; W^2 lap(phi) -> dimensionless ; reaction term = 2*p*(p - 1)*(15*U*lam*p**2 - 15*U*lam*p - 2*p + 1) ; at phi=0: 0 ; at phi=1: 0 ; divisible by phi(1-phi): True

### S3. Phase-field equation with a growth limiter

Requirement 4.8 needs $\rho_v\ge0$, and conservation turns ice growth into a vapor sink. I therefore slow growth, never sublimation, where the vapor is nearly exhausted. The relaxation time $\tau_\phi$ is replaced by $\tau_\phi/\sigma_v$ when $\phi_t>0$, with $\sigma_v=\min(1,\rho_v/(\epsilon_v\rho_{vs}))$. The map $\phi_t\mapsto\tau_{eff}\phi_t$ is monotone, so it gives $\phi_t=\sigma_vA/\tau_\phi$ for $A>0$ and $A/\tau_\phi$ for $A\le0$. The model is unchanged wherever $\rho_v\ge\epsilon_v\rho_{vs}$ or $\phi_t\le0$. This limiter is my construction; no checked claim supports it.

$$
\tau_\phi(T)\big(\phi_t+G_{lim}(\phi_t,\rho_v,T)\big)-\nabla\cdot(W^2\nabla\phi)+f'(\phi)-\lambda_c(T)g'(\phi)U=0,\qquad \phi_t-\partial_t\phi=0
$$

*Uses:* S2. *Operation:* set $\tau_{eff}\phi_t=A$ with $\tau_{eff}\phi_t=\tau_\phi(\phi_t+G_{lim})$, $G_{lim}=\max(0,\epsilon_v\rho_{vs}/\rho_v-1)\max(\phi_t,0)$. *Checked by:* `check_s3` in `scratch/check.py`: S3: 1/sigma - 1 identity OK; tau(phi_t + (1/sigma-1)Max(phi_t,0)) - A for A in (-2,-1/3,0,1/5,4): [0, 0, 0, 0, 0] ; slopes tau and tau/sigma > 0

### S4. Water density and water flux

The water per unit volume is ice plus vapor, weighted by $h=\phi$. The diffusive flux is the full mole-fraction form of S038 S1 (S037.Q2) times the gas fraction $q=1-\phi$. The anti-trapping flux is proportional to $\partial_t\phi$, to $W$ and to the density jump, and points along the normal (claims plapp_2011-c010, echebarria_2004_5e35-c046). It carries the same factor $\sigma_v$ as S3, and $a_{at}$ is left named.

$$
m=\rho_i\phi+(1-\phi)\rho_v,\quad \mathbf{J}=-m_wc_nD_v(1-\phi)\nabla x_v+\mathbf{J}_{at}=-\frac{D_v(T)(1-\phi)}{T}\nabla(\rho_vT)+\sigma_v\,a_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|}
$$

*Uses:* S1, S3, given. *Operation:* interpolate the S038 bulk density and flux with $h$ and $q$, and add the anti-trapping current. *Checked by:* `check_s4` in `scratch/check.py`: S4: -m_w c_n D (1-phi) grad x_v == -(D(1-phi)/T) grad(rho_v T): True ; d_t m -> kilogram / meter ** 3 / second ; div J_d -> kilogram / meter ** 3 / second ; div J_at -> kilogram / meter ** 3 / second

### S5. Water-mass equation in conservation form

Local water balance per unit volume, with $\mathbf{J}$ as the physical flux ($F_1=-\mathbf{J}$ in the model format). Expanding the time derivative gives the vapor form used in S9: ice growth ($\partial_t\phi>0$) is a vapor sink of strength $(\rho_i-\rho_v)\partial_t\phi$.

$$
\partial_t\big[\rho_i\phi+(1-\phi)\rho_v\big]+\nabla\cdot\mathbf{J}=0\iff(1-\phi)\partial_t\rho_v=-(\rho_i-\rho_v)\partial_t\phi-\nabla\cdot\mathbf{J}
$$

*Uses:* S4. *Operation:* local balance $\partial_tm+\nabla\cdot\mathbf{J}=0$, then the product rule on $\partial_tm$. *Checked by:* `check_s5` in `scratch/check.py`: S5: d_t[rho_i phi + (1-phi) rho_v] = (1-phi) d_t rho_v + (rho_i - rho_v) d_t phi: True

### S6. Energy equation in conservation form

The energy variable takes ice at $T_0$ as zero, as in S038 S4 (S037.Q3). Each phase holds its sensible heat, weighted by $h$, and the vapor holds $L_{sub}\rho_v$. All water moves as vapor, so the energy flux is conduction plus $L_{sub}\mathbf{J}$. Subtracting $L_{sub}$ times S5 leaves the familiar latent-heat source $L_{sub}\rho_i\partial_t\phi$ (claim kaempfer_plapp_2009-c025) and the $(\rho_ic_i-C_g)(T-T_0)\partial_t\phi$ term of S038 S7.

$$
\partial_t\Big[C(\phi)(T-T_0)+L_{sub}(1-\phi)\rho_v\Big]+\nabla\cdot\big[-k(\phi)\nabla T+L_{sub}\mathbf{J}\big]=0\ \Rightarrow\ \partial_t\big[C(\phi)(T-T_0)\big]-L_{sub}\rho_i\partial_t\phi=\nabla\cdot\big(k(\phi)\nabla T\big)
$$

*Uses:* S1, S4, S5, given. *Operation:* local balance $\partial_te+\nabla\cdot\mathbf{F}_E=0$, then subtract $L_{sub}\times$S5. *Checked by:* `check_s6` in `scratch/check.py`: S6: (R4 - L_sub R3) - [d_t(C(phi)(T-T_0)) - L_sub rho_i d_t phi - div(k(phi) grad T)] = 0 ; all terms watt / meter ** 3 ; C_g = 1842.5 J/(K m^3)

### S7. Exact conservation of total water and energy

S5 and S6 are pure divergence laws, so integrating over $\Omega$ with the divergence theorem leaves only boundary fluxes. These vanish on closed boundaries ($\mathbf{J}\cdot\boldsymbol{\nu}=\mathbf{F}_E\cdot\boldsymbol{\nu}=0$, the natural condition of the weak form) and cancel on periodic ones. This holds whatever $\tau_\phi$, $\lambda_c$, $a_{at}$, $\sigma_v$ and $G_{lim}$ are, so the next step cannot break it (requirement 4.3).

$$
\frac{d\mathcal{M}}{dt}=\frac{d}{dt}\int_\Omega m\,dV=-\oint_{\partial\Omega}\mathbf{J}\cdot\boldsymbol{\nu}\,dA=0,\qquad\frac{d\mathcal{E}}{dt}=\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf{F}_E\cdot\boldsymbol{\nu}\,dA=0
$$

*Uses:* S5, S6. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s7` in `scratch/check.py`: S7: int_0^ell d_t m = -(J(ell)-J(0)): True ; closed or periodic ends: 0 ; example flux with J(0)=J(ell)=0 gives 0

### S8. Ice fraction stays in [0, 1]

Both $f'$ and $g'$ carry the factor $\phi(1-\phi)$ (S2 check), so $A=W^2\nabla^2\phi$ wherever $\phi=0$ or $1$. At a first point where $\phi$ reaches 1, $\nabla^2\phi\le0$ gives $A\le0$, and the monotone map of S3 gives $\partial_t\phi\le0$. At a first point where $\phi$ reaches 0, $A\ge0$ gives $\partial_t\phi\ge0$. By the weak maximum principle for $\partial_t\phi=c\,(W^2\nabla^2\phi+\phi(1-\phi)r)$ with $c\in[\sigma_v/\tau_\phi,1/\tau_\phi]$ and $r$ bounded, $0\le\phi_0\le1$ implies $0\le\phi\le1$, so the ice fraction $\phi$ and the gas fraction $1-\phi$ stay in $[0,1]$. With $0<\phi_0<1$ the strong principle keeps the bounds strict.

$$
A\big|_{\phi=1}=W^2\nabla^2\phi\le0\Rightarrow\partial_t\phi\le0,\quad A\big|_{\phi=0}=W^2\nabla^2\phi\ge0\Rightarrow\partial_t\phi\ge0\ \Rightarrow\ 0\le\phi\le1
$$

*Uses:* S2, S3. *Operation:* evaluate $A$ at $\phi=1$ and $\phi=0$ with $\nabla\phi=0$, then a maximum-principle argument. *Checked by:* `check_s8` in `scratch/check.py`: S8: A at phi=1: W**2*lap ; A at phi=0: W**2*lap (and S2: reaction term zero at phi=0 and phi=1)

### S9. Vapor density stays non-negative

Take a first point where $\rho_v$ reaches 0 with $0<\phi<1$ (S8). There $\rho_v=0$, $\nabla\rho_v=0$ and $\nabla^2\rho_v\ge0$. The diffusive term reduces to $D_v(1-\phi)\nabla^2\rho_v\ge0$, and $\nabla\cdot\mathbf{J}_{at}=0$ because $\sigma_v=\rho_v/(\epsilon_v\rho_{vs})$ vanishes with zero gradient. Since $\sigma_v=0$, S3 forces $\partial_t\phi\le0$, so the sink $-\rho_i\partial_t\phi$ is $\ge0$. Hence $(1-\phi)\partial_t\rho_v\ge0$, and the usual first-touch (weak minimum principle) argument gives $\rho_v\ge0$ for $\rho_v(\cdot,0)\ge0$. This holds for classical solutions of the continuous equations; discrete positivity is not covered.

$$
(1-\phi)\partial_t\rho_v\big|_{\rho_v=0,\nabla\rho_v=0}=\underbrace{-\rho_i\partial_t\phi}_{\ge0}+\underbrace{D_v(T)(1-\phi)\nabla^2\rho_v}_{\ge0}-\underbrace{\nabla\cdot\mathbf{J}_{at}}_{=0}\ \ge0
$$

*Uses:* S3, S4, S5, S8. *Operation:* evaluate S5 at a first zero of $\rho_v$ (minimum-principle argument). *Checked by:* `check_s9` in `scratch/check.py`: S9: div J_d at touch point = (r_xx*phi - r_xx + r_yy*phi - r_yy + r_zz*phi - r_zz)*D_v(T) equals -D_v(1-phi) lap(rho_v): True ; div J_at at touch point = 0

### S10. Collected diffuse-interface equations

This collects S3, S5 and S6 as residuals $R_1$ to $R_4$ for the fields $\phi,\phi_t,\rho_v,T$, each in the form $F_0-\nabla\cdot F_1$. $R_3$ and $R_4$ are in conservation form with physical fluxes $\mathbf{J}$ and $\mathbf{F}_E$. The output contract is: ice fraction $\phi$, gas fraction $1-\phi$, temperature $T$, vapor density $\rho_v$. I parsed the hand-written result string back and compared it with the symbolic build.

$$
(R_1,R_2,R_3,R_4)=0
$$

*Uses:* S3, S5, S6. *Operation:* collect the equations. *Checked by:* `check_result_clean` in `scratch/check.py`: clean result string parses to the built residuals: [0, 0, 0, 0]

## Result

$$
\begin{aligned}&R_1=\phi_t-\partial_t\phi=0,\\&R_2=\tau_\phi(T)\big(\phi_t+G_{lim}(\phi_t,\rho_v,T)\big)-\nabla\cdot(W^2\nabla\phi)+2\phi(1-\phi)(1-2\phi)-\lambda_c(T)\,30\phi^2(1-\phi)^2\Big(\frac{\rho_v}{\rho_{vs}(T)}-1\Big)=0,\\&R_3=\partial_t\big[\rho_i\phi+(1-\phi)\rho_v\big]+\nabla\cdot\mathbf{J}=0,\quad\mathbf{J}=-\frac{D_v(T)(1-\phi)}{T}\nabla(\rho_vT)+\sigma_v(\rho_v,T)\,a_{at}W(\rho_i-\rho_v)\,\phi_t\frac{\nabla\phi}{|\nabla\phi|},\\&R_4=\partial_t\Big[\big(\phi\rho_ic_i+(1-\phi)C_g\big)(T-T_0)+L_{sub}(1-\phi)\rho_v\Big]+\nabla\cdot\Big[-\big(\phi k_i+(1-\phi)k_a\big)\nabla T+L_{sub}\mathbf{J}\Big]=0\end{aligned}
$$

Graded SymPy form:

```
(phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), tau_phi(T(x, y, z, t))*(phi_t(x, y, z, t) + G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))) - (Derivative(W**2*Derivative(phi(x, y, z, t), x), x) + Derivative(W**2*Derivative(phi(x, y, z, t), y), y) + Derivative(W**2*Derivative(phi(x, y, z, t), z), z)) + 2*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - lam_c(T(x, y, z, t))*30*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1), Derivative(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t), t) + Derivative((-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), x) + Derivative((-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), y) + Derivative((-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), z), Derivative((phi(x, y, z, t)*rho_i*c_i + (1 - phi(x, y, z, t))*C_g)*(T(x, y, z, t) - T_0) + L_sub*(1 - phi(x, y, z, t))*rho_v(x, y, z, t), t) + Derivative(-(phi(x, y, z, t)*k_i + (1 - phi(x, y, z, t))*k_a)*Derivative(T(x, y, z, t), x) + L_sub*(-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), x) + Derivative(-(phi(x, y, z, t)*k_i + (1 - phi(x, y, z, t))*k_a)*Derivative(T(x, y, z, t), y) + L_sub*(-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), y) + Derivative(-(phi(x, y, z, t)*k_i + (1 - phi(x, y, z, t))*k_a)*Derivative(T(x, y, z, t), z) + L_sub*(-D_v(T(x, y, z, t))*(1 - phi(x, y, z, t))/T(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z) + sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*a_at*W*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), z))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of the dynamics by the positivity limiter ($G_{lim}$, $\sigma_v$) | Nothing is dropped: the limiter is in the result. It changes the model only where $\rho_v<\epsilon_v\rho_{vs}$, and in the phase-field equation only where $\phi_t>0$. With $\epsilon_v\le10^{-3}$, growth there would need $\lambda_cg'U$ near $-\lambda_cg'$ to be outweighed by the curvature term. This happens only in profile tails with $\phi\lesssim W\|\chi\|/(30\lambda_c)\sim10^{-5}$, so the relative change of $v_n$ is of order $10^{-5}$. Kinetics-limited sublimation into $\rho_v=0$ at $\alpha_c=10^{-4}$ has $\rho_v\approx\rho_{vs}L/\ell_k\gtrsim0.05\rho_{vs}$ at the ice, so the limiter is inactive there. |
| Stefan flow, vapor heat capacity, surface energy in the energy balance, Soret/Dufour | These are carried over from S038 (relative sizes $\le0.6\%$, $\le0.4\%$ of $C_g$, about $8\times10^{-4}$, and no cited coefficient). |
| Small terms kept on purpose | $(1-\phi)\rho_v$ against $\rho_i\phi$ ($6.7\times10^{-10}$ to $5.3\times10^{-6}$), $\rho_v$ in $\rho_i-\rho_v$ (same ratio), $C_g$ against $\rho_ic_i$ ($10^{-3}$) and $\nabla T/T$ in the flux (3 to 5% of thermally driven flux) are all kept in the result. |

## Questions

- {'to': 'foreman', 'text': "I did not receive the S037 answers. I took T_0 (energy reference: ice at T_0) equal to S038's T_ref, the run temperature, and C_g evaluated at T_0, as S038 states S037.Q3 requires. Please confirm."}
- {'to': 'foreman', 'text': 'No checked claim gives a way to keep the vapor density non-negative. I built it in with my own limiter: ice growth is slowed by the factor sigma_v = Min(1, rho_v/(eps_v rho_vs)) and the anti-trapping flux carries the same factor. Sublimation is unchanged, and the model is unchanged wherever rho_v >= eps_v rho_vs. It uses Max and Min (allowed in the model format) and is not smooth at phi_t = 0 and rho_v = eps_v rho_vs. Is this acceptable, and may eps_v = 1e-3 be used? The alternative is a log-density field, which only turns a negative density into a blow-up.'}
- {'to': 'foreman', 'text': 'The vapor equation degenerates where phi = 1 (gas fraction 0), and the anti-trapping normal grad(phi)/\|grad(phi)\| is undefined where grad(phi) = 0. The proofs assume 0 < phi_0 < 1. The gridded initial ice fraction (0 or 1) must therefore be mapped strictly inside (0, 1), for example by a tanh profile of width W, and \|grad phi\| needs a small regularization in the model file. Should these be settled in the thin-interface step or in the model-file step?'}
- {'to': 'foreman', 'text': 'The thin-interface step may need a shape function a_at(phi) instead of a constant, and a non-linear conductivity interpolation (unequal k_i and k_a). Neither changes S7 to S9, because conservation and the bounds hold for any choice. Is it acceptable that the next step may revise these named choices?'}

