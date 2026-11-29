# 20261125-201254_S064_derive

Run `20261126-120616_20261125-201254_S064_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S063 with one change: the parse check rejected 'Max' and 'Min', which were not declared. Max, Min and Abs are allowed functions in section 7. Use them freely and declare them as functions in your symbols. The rest is as in S063. (A) Regularize the vapor-density row where ice fills the pore space (gas factor goes to 0 as phi goes to 1), at all times, not only at t = 0. Bound its effect on total water mass (4.3) and on the vapor-density output over the T and alpha_c ranges. Show that the fractions stay physical (4.8) by construction, without solver bounds. Give each new constant (delta_w, delta_a) its bounds and basis. State the phi or mass-residual tolerance that the delta_a lower bound assumes, or the smallest admissible dt (S063.Q4). (B) Using the psi-based contract and the cancellation-free S_m (S063.Q2), show that the round trip is exact within a stated round-off tolerance over every physical state (fractions 0 to 1, T in range, rho_v from 0 upward) and inside grains, with each field's value there. Give the initial-ice mass-error bound, its scaling with xi_g and ell_s, and the xi_g tightening rule: option (a) within the 4.10 cap, else (c) as a known limit (S063.Q3). Cite only passing claims: S061, S060, and Fourteau (S055) (S063.Q5). Use no reserved SymPy names. Keep checks self-contained and fast, and check units.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\max(a,b)$ | function: larger of its arguments (allowed model-format function, section 7) | 1 | 1 | introduced |
| $\min(a,b)$ | function: smaller of its arguments (allowed model-format function, section 7) | 1 | 0.5 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1 (Helmholtz filter of pore_mask, length ell_s); physical everywhere | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (S050); stated value 0 inside grains | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to d phi/dt (S050); 0 inside grains; not part of the output contract | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume; frozen at its initial value inside grains (no meaning there) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature through ice, gas and grain | $\mathrm{K}$ | 200 | introduced |
| $S_m(\psi_s)$ | function: cancellation-free sharpened wall indicator psi = 0.5 (2a)^m + 0.5 Max(1 - (2-2b)^m, 0), a = Min(Max(psi_s,0),1/2), b = Max(Min(psi_s,1),1/2); equal to the S050 S_m in exact arithmetic | 1 | 1 | introduced |
| $F_r(\psi_s)$ | function: cancellation-free complement 1 - S_m(psi_s) = 0.5 (2-2b)^m + 0.5 Max(1 - (2a)^m, 0); the output grain fraction | 1 | 0.3 | introduced |
| $\hat\phi$ | function: clamped phase field Min(Max(phi,0),1), used in storage, fractions, C, k and the diffusive flux | 1 | 0.5 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) (short name in equations) | 1 | 1 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $g_a$ | regularized gas factor 1 - phi_hat + delta_a of the vapor storage | 1 | 0.5 | introduced |
| $m_\delta$ | regularized water content per unit pore volume rho_i phi_hat + g_a rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\mathcal M_\delta$ | conserved total integral of w m_delta over Omega | $\mathrm{kg}$ | 1e-12 | introduced |
| $\mathcal M$ | physical water mass, integral of w (rho_i phi_hat + (1 - phi_hat) rho_v) | $\mathrm{kg}$ | 1e-12 | introduced |
| $\Delta\mathcal M$ | largest change of the physical water mass over a run caused by delta_a | $\mathrm{kg}$ | 1e-22 | introduced |
| $\rho_{v,max}$ | largest vapor density in the run, rho_vs(T_hi)(1 + U_cap)(1 + eps_rho); 4.9e-3 at 273.15 K | $\mathrm{kg\,m^{-3}}$ | 0.0049 | introduced |
| $V_p$ | volume of the domain weighted by w (pore volume plus delta_w times the grain volume) | $\mathrm{m^{3}}$ | 2e-15 | introduced |
| $\delta_a$ | gas-factor floor of the vapor storage (new constant); value 1e-2 | 1 | 0.01 | introduced |
| $\delta_w$ | storage-weight floor of S043/S050; value 1e-6 | 1 | 1e-06 | introduced |
| $\delta_{max}$ | upper tolerance for delta_w: largest accepted relative kinetic factor error w/psi - 1 at psi >= 1/2 and contract-vs-storage mismatch (1e-5, the S048 value used as a tolerance) | 1 | 1e-05 | introduced |
| $\eta_c$ | smallest accepted ratio of a storage diagonal to its pore value (conditioning floor; my choice 1e-10) | 1 | 1e-10 | introduced |
| $\epsilon_t$ | tolerance on the relative change of the gas vapor relaxation time (my choice 1e-2) | 1 | 0.01 | introduced |
| $\epsilon_\rho$ | tolerance on the vapor-density shift at a bulk-ice node, relative to rho_vs(T_lo) (my choice 1e-2) | 1 | 0.01 | introduced |
| $\epsilon_\phi$ | assumed bound on the solver error \|phi - 1\| at bulk-ice nodes (6.7e-14 at delta_a = 1e-2); an absolute R_phi tolerance of 2 eps_phi | 1 | 6.7e-14 | introduced |
| $T_{lo}$ | lowest temperature of the range, 193.15 K (parameters.json) | $\mathrm{K}$ | 193 | introduced |
| $\rho_{vs}(T)$ | function: saturation vapor density over flat ice m_w p_ice(T)/(k_B T), p_ice from Murphy-Koop Eq. (7), claims murphy_2005_322a-c001, -c002 (S061) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $D_v(T)$ | function: vapor diffusivity in air 0.2178e-4 (T/273.15)^1.81 m^2/s at 1 atm, claims massman_1998_f7c2-c001, -c007 (S060) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\sigma_v(\rho_v,T)$ | function: vapor-availability factor Min(1, rho_v/(eps_v rho_vs)) of S039/S050 | 1 | 1 | introduced |
| $\mathbf J$ | water flux per unit psi-weighted area (diffusion with (1 - phi_hat) plus anti-trapping); physical flux psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $C$ | volumetric heat capacity w phi_hat rho_i c_i + w (1 - phi_hat) C_g + (1 - w) rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi_hat k_i + w (1 - phi_hat) k_a + (1 - w) k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $T_0$ | energy reference temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $W$ | ice-gas interface width (numerical length, S048 value rule W = h) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041/S050) | 1 | 0.707 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (5.457 at the value rule) | 1 | 5.46 | introduced |
| $\psi_{min}$ | division floor of the inverse map, 1e-300; psi below it only where psi_s < 6.0e-56 (more than 81 um inside a grain) or psi_s <= 0 | 1 | 1e-300 | introduced |
| $f_i$ | output ice volume fraction psi phi_hat | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction psi (1 - phi_hat) | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction F_r(psi_s) = 1 - psi | 1 | 0.3 | introduced |
| $\rho_{v,out}$ | output vapor density Max(rho_v, 0) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $\Delta\mathcal M_0$ | initial-ice mass error: input ice mass minus model ice mass at t = 0 | $\mathrm{kg}$ | 1e-15 | introduced |
| $A_{ic}$ | area of grain surface in contact with initial ice (per unit depth in 2D: a length) | $\mathrm{m^{2}}$ | 1e-10 | introduced |
| $V_{i0}$ | initial ice volume from the gridded ice fraction (per unit depth in 2D: an area) | $\mathrm{m^{3}}$ | 5e-16 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (numerical length; value rule c_xi h) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length, S049; 0.643 um) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature magnitude (1/2.5 um for 5 um grains, S049) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\epsilon_0$ | accepted relative initial-ice mass error (test tolerance; 1e-2 used for numbers) | 1 | 0.01 | introduced |
| $c_\xi$ | mesh rule xi_g >= c_xi h, c_xi = 0.7129 (S048 S2) | 1 | 0.713 | introduced |
| $h_{cap}$ | smallest mesh spacing the 4.10 unknown budget allows for the sample (0.16518 um for 90 x 48 um, S048 S12) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $u$ | gas share 1 - phi_hat at a bulk-ice node | 1 | 1e-14 | introduced |
| $\rho_{v0}$ | vapor density at a bulk-ice node before a solver dip | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $A$ | amplitude of a transient vapor departure in the gas | $\mathrm{kg\,m^{-3}}$ | 1e-08 | introduced |
| $\ell_p$ | pore-scale diffusion distance, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $U_{cap}$ | supersaturation at which the tilt hits s_cap, s_cap/lambda_c (0.0121 to 0.0171, S050 S10) | 1 | 0.0171 | introduced |
| $e_0$ | relative initial-ice mass error Delta_M0/(rho_i V_i0) | 1 | 0.028 | introduced |
| $\epsilon_{mach}$ | double-precision unit roundoff 2.2e-16 | 1 | 2.2e-16 | introduced |
| $\Omega$ | computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $d$ | distance from a flat grain wall into the pore | $\mathrm{m}$ | 1e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: Given: the S050 equation set ($\psi=S_m(\psi_s)$, $w=\delta_w+(1-\delta_w)\psi$, $R_m$, $R_e$, $R_\phi$ with $G_{lim}$ and $\sigma_v$), the S049 flat-wall profile and wall shift $\ell_s^2\kappa_g/2$, and the S048 mesh rule $\xi_g\ge c_\xi h$ with $h_{cap}=0.16518\,\mu$m.
- **A3.** A3: $\rho_{vs}(T)=m_wp_{ice}(T)/(k_BT)$ with Murphy-Koop Eq. (7) (passing claims murphy_2005_322a-c001, -c002) and $D_v$ from Massman (passing claims massman_1998_f7c2-c001, -c007).
- **A4.** A4: Clamps act pointwise ($\hat\phi$, $S_m$), and the storage is an algebraic function of the fields, so that $\partial_t$ of the storage is a pure time derivative.
- **A5.** A5: Tolerances (my choices, to be replaced by the test tolerances): $\epsilon_t=\epsilon_\rho=10^{-2}$, $\eta_c=10^{-10}$, $\delta_{max}=10^{-5}$, $\epsilon_0=10^{-2}$; values $\delta_a=10^{-2}$, $\delta_w=10^{-6}$, $\psi_{min}=10^{-300}$.

## Derivation

### S1. Clamped phase field and floored gas factor

The vapor row of S050 has storage $w(1-\phi)$ and diffusivity $\propto(1-\phi)$. Both vanish where ice fills the pore ($\phi=1$), and they turn negative if the discrete $\phi$ overshoots 1. I clamp $\phi$ to $\hat\phi\in[0,1]$ and add a constant floor $\delta_a$ to the gas factor of the vapor storage only, never to the flux. This holds at every time, not only at $t=0$.

$$
\hat\phi=\min(\max(\phi,0),1),\ g_a=1-\hat\phi+\delta_a\ge\delta_a,\ m_\delta=\rho_i\hat\phi+g_a\rho_v,\ \partial_t(wm_\delta)=wg_a\partial_t\rho_v+w(\rho_i-\rho_v)\partial_t\hat\phi\ (\partial_t\psi_s=0)
$$

*Uses:* given, A2. *Operation:* define $\hat\phi$, $g_a$ and $m_\delta$; take $\partial_t$ of $wm_\delta$ by the product rule. *Checked by:* `check_s1` in `scratch/check.py`: S1: d_t[w m_delta] - [w g_a d_t rho_v + w (rho_i - rho_v) d_t phi_hat + m_delta d_t w] = 0 ; min gas factor g_a over phi in [-3,4] = 0.01 (delta_a = 0.01 )

### S2. Regularized water row

Substituting $m_\delta$ into the S050 water balance gives a row that is still a pure divergence law. Its $\partial_t\rho_v$ coefficient is $wg_a\ge w\delta_a>0$ for every $\phi$, so the Jacobian row stays regular in bulk ice. $\delta_a$ does not enter $\mathbf J$, so no vapor flows through ice.

$$
R_m=-\partial_t\big[w(\rho_i\hat\phi+(1-\hat\phi+\delta_a)\rho_v)\big]-\nabla\cdot(\psi\mathbf J),\ \ \mathbf J=-\frac{D_v(T)(1-\hat\phi)}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|}
$$

*Uses:* S1, given. *Operation:* substitute S1 into S050 $R_m$, with $(1-\phi)\to(1-\hat\phi)$ in the diffusive flux. *Checked by:* `check_s2` in `scratch/check.py`: S2: R_m - [-(w g_a d_t rho_v + w (rho_i - rho_v) d_t phi_hat) - d_x(psi J)] = 0 ; delta_a in flux J: False

### S3. Energy row consistent with the water row

The latent energy stored with the vapor must use the same factor $g_a$; otherwise $R_e-L_{sub}R_m$ would keep a $\delta_a$ source. With $C$ and $k$ built from $\hat\phi$, both stay positive for any $\phi$. Subtracting $L_{sub}R_m$ leaves conduction with the latent source $L_{sub}\rho_i\partial_t(w\hat\phi)$ and no $\delta_a$.

$$
R_e=-\partial_t\big[C(\hat\phi)(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\mathbf F_E,\quad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\hat\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given. *Operation:* replace $(1-\phi)\to g_a$ in the S050 latent storage and $\phi\to\hat\phi$ in $C$, $k$; subtract $L_{sub}R_m$. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C (T-T_0)) + L_sub rho_i d_t(w phi_hat) + d_x(k d_x T)] = 0 ; delta_a left in R_e - L_sub R_m: False

### S4. 4.3: exact conservation and the delta_a mass bound

$R_m$ and $R_e$ are divergence laws for any storage function, so $\mathcal M_\delta$ and $\mathcal E$ are conserved exactly on closed or periodic boundaries. The physical mass $\mathcal M$ differs from $\mathcal M_\delta$ by $\delta_a\int w\rho_v$, so its change over a run is bounded by $\delta_a\rho_{v,max}V_p$. Per unit ice mass this is $\delta_a\rho_{v,max}/\rho_i=6.8\times10^{-12}$ at 193 K and $5.4\times10^{-8}$ at 273 K for $\delta_a=10^{-2}$. $\alpha_c$ enters only through $\rho_{v,max}$, via $U\le U_{cap}$. With no ice ($\hat\phi=0$), $\mathcal M_\delta=(1+\delta_a)\mathcal M$, so $\mathcal M$ is conserved exactly.

$$
\frac{d\mathcal M_\delta}{dt}=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\quad|\Delta\mathcal M|=\delta_a\Big|\Delta\!\int_\Omega w\rho_v\,dV\Big|\le\delta_a\rho_{v,max}V_p
$$

*Uses:* S2, S3. *Operation:* integrate over $\Omega$, divergence theorem; subtract $\delta_a\int w\rho_v$. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic sample, phi in [-0.30, 1.68] (clamp active): int d_x(psi J) dx = -1.7e-23 (flux scale 6.4e-07) ; int d_x F_E dx = 0.0e+00 (scale 8.2e+04) ; mass drift per unit ice mass at delta_a=1e-2, U<=0.0171: T=193.15: 6.80e-12 ; T=233.15: 1.32e-09 ; T=273.15: 5.37e-08

### S5. Effect of delta_a on the vapor-density output

(i) The storage jump across an ice surface is $m_\delta(1)-m_\delta(0)=\rho_i-\rho_v$, the same as without $\delta_a$. So the interface mass balance, and hence the kinetics for every $\alpha_c$ and $T$, is unchanged. Steady states (curvature and gradient tests) are unchanged exactly. (ii) In gas, $\delta_a$ only scales the storage by $1+\delta_a$, so a transient follows $\rho(x,t/(1+\delta_a))$. Its error is at most $\delta_aA/e$ for a decaying departure of amplitude $A$, lasting $\ell_p^2/D_v=5$ to $9\,\mu$s over the $T$ range.

$$
m_\delta(1)-m_\delta(0)=\rho_i-\rho_v,\qquad|\rho_v^{\delta}(t)-\rho_v(t)|\le\frac{\delta_a}{1+\delta_a}\sup_t t|\partial_t\rho_v|\le\frac{\delta_a A}{e}
$$

*Uses:* S1, S2. *Operation:* evaluate the storage jump; time-rescale the linear gas problem and apply the mean-value theorem. *Checked by:* `check_s5` in `scratch/check.py`: S5: storage jump m(1) - m(0) = rho_i - rho_v ; rescaled-mode residual = 0 ; max|mode error|/A = 3.6605e-03 <= delta_a/e = 3.6788e-03 : True ; ell_p^2/D_v = 8.6e-06 s (193 K), 4.6e-06 s (273 K)

### S6. Bulk-ice row: what a solver dip does

At a bulk-ice node there is no flux, so backward Euler on the storage form keeps $m_\delta$ fixed and $\rho_v$ is a function of $u=1-\hat\phi$ alone. The step $dt$ cancels, so no smallest $dt$ is needed. The clamp gives $u\ge0$, so a dip only raises $\rho_v$ (positivity is automatic), and the shift is at most $\rho_iu/\delta_a$. Finding: if the time derivative is discretized by the chain rule with new-time coefficients, a dip from $u=0$ leaves an error $-u^2(\rho_i-\rho_{v0})/\delta_a^2$. At $\delta_a=10^{-4}$ with $10^{-9}$ dips this drove $\rho_v$ negative; it stays negligible inside the S7 tolerance.

$$
\rho_v(u)=\frac{\delta_a\rho_{v0}+\rho_iu}{u+\delta_a},\qquad0\le\rho_v-\rho_{v0}=\frac{u(\rho_i-\rho_{v0})}{u+\delta_a}\le\frac{\rho_iu}{\delta_a}
$$

*Uses:* S2, A4. *Operation:* backward Euler on the local row; solve for $\rho_v$. *Checked by:* `check_s6` in `scratch/check.py`: S6: storage form: max rel local-mass error 1.2e-16 at all three settings, min rho_v/rho_v0 1.000 ; max shift/rho_v0 1.0e-02 (delta_a=1e-2, |phi error|<=6.7e-14), 1.5e+02 (1e-2, 1e-9), 1.5e+04 (1e-4, 1e-9) ; chain form: |rho_v - rho_v(u)|/rho_v0 8.3e-12 (1e-2, 6.7e-14), 8.1e-04 (1e-2, 1e-9), 8.1e+00 with min rho_v/rho_v0 -7.04 (1e-4, 1e-9) ; storage-form BE minus rho_v(u): 0 ; chain-form minus rho_v(u) to O(u^2): -u**2*(rho_i - rho_v0)/delta_a**2

### S7. Bounds on delta_a and the phi tolerance they assume

Upper bound: the gas relaxation time may change by at most $\epsilon_t$ (S5), so $\delta_a\le\epsilon_t$. Lower bound: a solver dip $\epsilon_\phi$ may shift bulk-ice $\rho_v$ by at most $\epsilon_\rho\rho_{vs}$ (S6). This binds at $T_{lo}=193.15$ K, where $\rho_{vs}$ is smallest. With $\delta_a=\epsilon_t=\epsilon_\rho=10^{-2}$ the assumed tolerance is $\epsilon_\phi\le6.7\times10^{-14}$, that is, an absolute $R_\phi$ tolerance of $1.3\times10^{-13}$, since $f''(1)=2$. This also bounds the chain-rule drift of S6 for up to $\rho_i/(\epsilon_\rho\rho_{vs})\approx1.5\times10^{11}$ steps.

$$
\frac{\rho_i\epsilon_\phi}{\epsilon_\rho\rho_{vs}(T_{lo})}\le\delta_a\le\epsilon_t\ \Rightarrow\ \epsilon_\phi\le\frac{\epsilon_\rho\delta_a\rho_{vs}(T_{lo})}{\rho_i}=6.7\times10^{-14}
$$

*Uses:* S5, S6, A3. *Operation:* impose the two tolerances on S5 and S6; evaluate at 193.15, 233.15, 273.15 K. *Checked by:* `check_s7` in `scratch/check.py`: S7: T=193.15 rho_vs=6.1483e-07 eps_phi<=6.69e-14 ; T=233.15 rho_vs=1.1937e-04 eps_phi<=1.30e-11 ; T=273.15 rho_vs=4.8479e-03 eps_phi<=5.28e-10 ; binding T = 193.15 K ; delta_a = 1e-2: lower bound 1.00e-02, upper 1e-02 ; f''(1) = 2 -> |phi error| <= |r_phi|/(2 psi), atol_phi <= 1.34e-13

### S8. 4.8: vapor density stays nonnegative at every phi

S050 S7's first-touch argument divided by $w(1-\phi)$, which fails at $\phi=1$. With $g_a\ge\delta_a$ it holds for every $\hat\phi\in[0,1]$. At a first zero of $\rho_v$, $\sigma_v=0$, the limiter $G_{lim}$ forces $\partial_t\hat\phi\le0$, and $\nabla^2\rho_v\ge0$. The output $\rho_{v,out}=\max(\rho_v,0)$ is nonnegative by construction in the discrete solution as well.

$$
wg_a\partial_t\rho_v\big|_{\rho_v=0}=-w\rho_i\partial_t\hat\phi+\psi D_v(1-\hat\phi)\nabla^2\rho_v\ge0,\quad g_a\ge\delta_a>0
$$

*Uses:* S1, S2, given. *Operation:* evaluate the S2 vapor form at a minimum with $\rho_v=0$. *Checked by:* `check_s8` in `scratch/check.py`: S8: d_x(psi J_d) + psi D_v (1-phi_hat) rho_v'' at uniform T, phi_hat, psi = 0 ; min g_a on [0,1] at delta_a=1e-2 = 0.01

### S9. Cancellation-free S_m and its complement

The S050 text $\tfrac12(2a)^m-\tfrac12(2-2b)^m+\tfrac12$ is evaluated as $(\tfrac12(2a)^m-\tfrac12)+\tfrac12$ and returns exactly 0 inside grains. Wrapping $1-(2-2b)^m$ in $\max(\cdot,0)$ keeps it as one argument through SymPy flattening; it is exactly 0 for $\psi_s\le\tfrac12$. The same holds for the complement $F_r=1-S_m$. Both equal S050's $S_m$ in exact arithmetic.

$$
S_m=\tfrac12(2a)^m+\tfrac12\max\big(1-(2-2b)^m,0\big),\ F_r=\tfrac12(2-2b)^m+\tfrac12\max\big(1-(2a)^m,0\big),\ a=\min(\max(\psi_s,0),\tfrac12),\ b=\max(\min(\psi_s,1),\tfrac12)
$$

*Uses:* given. *Operation:* regroup the S050 $S_m$ with $\max(\cdot,0)$; parse the printed text and evaluate in double precision. *Checked by:* `check_s9` in `scratch/check.py`: S9: psi_s=1e-30: exact S_m=4.282434e-163, new form=4.282434e-163 (rel 0.0e+00), S050 form=0.000000e+00 ; psi_s=1e-12: new 7.205941e-65 (rel 0), S050 0 ; psi_s=1-1e-12: exact 1-S_m=7.205941e-65, F_r=7.205071e-65 ; exact arithmetic: S_new - S_old = [0,0,0,0,0] ; S_new + F_r - 1 = [0,0,0,0,0]

### S10. psi-based contract: fractions physical by construction

The fractions are built from $\psi$ (not from $w$, which would need $w-\delta_w$ on the way back) and from $\hat\phi$. The clamps make each factor lie in $[0,1]$ for any real $\psi_s$, $\phi$, in floating point as well, because rounding is monotone. So 4.8 holds without solver bounds. The sum is 1 to one ulp.

$$
f_i=\psi\hat\phi,\ f_g=\psi(1-\hat\phi),\ f_r=F_r(\psi_s),\ \rho_{v,out}=\max(\rho_v,0),\ T;\quad0\le f_i,f_g,f_r\le1,\ |f_i+f_g+f_r-1|\le\epsilon_{mach}
$$

*Uses:* S1, S9. *Operation:* define the output contract; bound each factor. *Checked by:* `check_s10` in `scratch/check.py`: S10: 2e5 random states, psi_s in [-1,2], phi in [-1,2], rho_v in [-1e-3,1e-2]: fractions in [0,1] and rho_v_out >= 0: True ; max |f_i+f_g+f_r-1| = 2.2e-16 (1.0 eps)

### S11. Inverse map and round-trip tolerance; values in grains

The inverse takes $\psi_s$ from whichever of $f_i+f_g$ and $f_r$ is at most $\tfrac12$, so neither side cancels. Over physical states ($\psi_s\in[0,1]$, $\phi\in[0,1]$, $\rho_v\ge0$, $T$ in range) the round trip has these tolerances: $\psi_s$ within $16\epsilon_{mach}$ relative ($\psi_s\le\tfrac12$) or absolute (above); $\phi$ within $2\epsilon_{mach}$ absolute where $\psi\ge\psi_{min}$; $\rho_v$ and $T$ exactly. In grains where $\psi<\psi_{min}$ (discrete $\psi_s\le0$, or more than 81 $\mu$m deep), the map returns the stated values $\psi_s=0$, $\phi=0$, $\phi_t=0$ and $\rho_v=\rho_{v,0}$ (frozen, no meaning); $T$ is physical.

$$
\psi_s=\tfrac12\big(2\min(f_i+f_g,\tfrac12)\big)^{1/m}+\tfrac12\max\big(1-(2\min(f_r,\tfrac12))^{1/m},0\big),\quad\phi=\frac{f_i}{\max(f_i+f_g,\psi_{min})},\quad\rho_v=\rho_{v,out}
$$

*Uses:* S9, S10. *Operation:* invert S10 pointwise; evaluate the round trip on a grid of states. *Checked by:* `check_s11` in `scratch/check.py`: S11: psi_s<=1/2: max rel err 1.8e-15 (8.2 eps) ; psi_s>1/2: max abs err 0.0e+00 (0.0 eps) ; phi where psi>=1e-300: max abs err 1.1e-16 (0.5 eps) ; rho_v: 0.0e+00 ; grain states (psi_s=-0.1, 0, 1e-70; phi=0; rho_v=6e-7) back -> [(0.0, 0.0, 6e-07)] x3 ; psi < 1e-300 needs psi_s < 6.01e-56, depth 81.3 um at ell_s = 0.643 um

### S12. Bounds and basis of delta_w

Upper bound: the kinetic factor $w/\psi-1=\delta_w(1-\psi)/\psi\le\delta_w$ where $\psi\ge\tfrac12$. The contract-versus-storage mismatch $\delta_w\int(1-\psi)m_\delta$ is also of relative size $\delta_w$. Both must stay below $\delta_{max}=10^{-5}$. Lower bound: the smallest storage diagonal, $w g_a\ge\delta_w\delta_a$ for ice on the grain side, must stay above $\eta_c$ relative to its pore value. The value $\delta_w=10^{-6}$ meets both with $\delta_a=10^{-2}$.

$$
\frac{\eta_c}{\delta_a}\le\delta_w\le\delta_{max}:\ 10^{-8}\le10^{-6}\le10^{-5}
$$

*Uses:* S1, S10, given. *Operation:* bound $w/\psi-1$ and the smallest storage coefficient. *Checked by:* `check_s12` in `scratch/check.py`: S12: delta_w delta_a = 1e-08 >= eta_c = 1e-10 : True ; delta_w <= delta_max = 1e-5 : True ; w/psi - 1 at psi = 1/2: 1.0e-06 ; delta_w C_g/(rho_r c_r) = 7.8e-10

### S13. Initial-ice mass error and its scaling

With $\phi_0=\min(1,f_{ice,0}/\max(\psi,\psi_{min}))$, ice that the input places where $\psi<f_{ice,0}$ is clipped. On a flat wall the pore-side deficit is $\int_0^\infty(1-\psi)\,dd=\xi_g/2$. The S049 S8 wall shift $\ell_s^2\kappa_g/2$ adds to it where the wall is concave, and the $\delta_w$ storage adds $\delta_wV_{i0}$. The error is linear in $\xi_g$ and quadratic in $\ell_s$. At the value rule it is $0.142\,\mu$m per unit wetted area: $e_0=2.8\%$ for $A_{ic}/V_{i0}=0.2\,\mu$m$^{-1}$.

$$
\Delta\mathcal M_0\le\rho_i\Big[A_{ic}\frac{\xi_g+\ell_s^2\kappa_{g,max}}{2}+\delta_wV_{i0}\Big],\qquad\int_0^\infty(1-\psi)\,dd=\frac{\xi_g}{2}
$$

*Uses:* S9, S10, given. *Operation:* integrate $f_{ice,0}-w\hat\phi_0$ across a wall; add the S049 S8 curvature shift. *Checked by:* `check_s13` in `scratch/check.py`: S13: flat wall int_0^inf (1 - psi) dd = xi_g/2 ; (xi_g + ell_s^2 kappa)/2 = 0.1416 um (xi_g/2 = 0.0589, ell_s^2 kappa/2 = 0.0827) ; e_0 at A_ic/V_i0 = 0.2/um: 0.0283

### S14. xi_g tightening rule

Requiring $e_0\le\epsilon_0$ gives an upper bound on $\xi_g$, and the mesh rule gives the lower bound $c_\xi h$. Under the value rule ($\xi_g=c_\xi h$, $\ell_s^2\kappa_{g,max}=h$), $e_0=(1+c_\xi)hA_{ic}/(2V_{i0})+\delta_w$. Option (a): if $h_{req}=2(\epsilon_0-\delta_w)V_{i0}/((1+c_\xi)A_{ic})\ge h_{cap}$, run at $h_{req}$ within the 4.10 cap. Otherwise, option (c): run at $h_{cap}$ and report $e_0(h_{cap})$ as a known limit (2.8% at $A/V=0.2\,\mu$m$^{-1}$, 7.1% at $0.5\,\mu$m$^{-1}$).

$$
c_\xi h_{cap}\le\xi_g\le\frac{2(\epsilon_0-\delta_w)V_{i0}}{A_{ic}}-\ell_s^2\kappa_{g,max}
$$

*Uses:* S13, given. *Operation:* solve S13 for $\xi_g$ at $e_0=\epsilon_0$; intersect with the mesh rule. *Checked by:* `check_s14` in `scratch/check.py`: S14: A/V=0.05/um eps_0=0.01: (a) h=0.233 um ; A/V=0.05/um eps_0=0.05: (a) h=1.168 um ; A/V=0.20/um eps_0=0.01: (c) e_0=0.0283 ; A/V=0.20/um eps_0=0.05: (a) h=0.292 um ; A/V=0.50/um eps_0=0.01: (c) e_0=0.0707 ; A/V=0.50/um eps_0=0.05: (c) e_0=0.0707

### S15. Units

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$ and every term of $R_e$ in W m$^{-3}$. The $\delta_a$ bounds are dimensionless, the mass bounds are in kg, and the $\xi_g$ bound is in m.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\delta_a]=1,\ [\Delta\mathcal M]=[\Delta\mathcal M_0]=\mathrm{kg},\ [\xi_g]=\mathrm m
$$

*Uses:* S2, S3, S4, S7, S13, S14. *Operation:* pint evaluation of each term. *Checked by:* `check_s15` in `scratch/check.py`: S15: R_m terms: {'kilogram / meter ** 3 / second'} ; R_e terms: {'watt / meter ** 3'} ; delta_a lower bound: dimensionless ; mass bound: kilogram ; initial-ice bound: kilogram ; xi_g,req: meter

### S16. Collected result

The tuple holds $R_m$, $R_e$, the definitions of $S_m$, $F_r$ and $\hat\phi$, the contract and its inverse (all $=0$), and the bounds (all $\le0$): $\delta_a$ (two), $\delta_w$ (two), the mass bound, the initial-ice bound, and the two $\xi_g$ bounds. $R_{\psi_s}$, $R_{\phi_t}$, $R_\phi$ and the coefficient relations are those of S050, unchanged. The printed text parses back identically and uses no reserved or undeclared names.

$$
(R_m,R_e,R_S,R_F,R_{\hat\phi},R_{f_i},R_{f_g},R_{f_r},R_{\rho_v},R^{-1}_{\psi_s},R^{-1}_\phi)=0,\quad(B_{\delta_a}^{\pm},B_{\delta_w}^{\pm},B_{\mathcal M},B_{\mathcal M_0},B_{\xi}^{\pm})\le0
$$

*Uses:* S2, S3, S7, S9, S10, S11, S12, S13, S14. *Operation:* collect. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 19 ; parsed minus built: [0 x19] ; reserved [] ; undeclared [] ; chars 4803

## Result

$$
\begin{aligned}&R_m=-\partial_t\big[w(\rho_i\hat\phi+(1-\hat\phi+\delta_a)\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\ \ \mathbf J=-\tfrac{D_v(1-\hat\phi)}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\tfrac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t\big[C(\hat\phi)(T-T_0)+L_{sub}w(1-\hat\phi+\delta_a)\rho_v\big]-\nabla\cdot\big(-k(\hat\phi)\nabla T+L_{sub}\psi\mathbf J\big)=0,\\&\psi=S_m(\psi_s)=\tfrac12(2a)^m+\tfrac12\max(1-(2-2b)^m,0),\ F_r=\tfrac12(2-2b)^m+\tfrac12\max(1-(2a)^m,0),\ a=\min(\max(\psi_s,0),\tfrac12),\ b=\max(\min(\psi_s,1),\tfrac12),\ \hat\phi=\min(\max(\phi,0),1),\\&f_i=\psi\hat\phi,\ f_g=\psi(1-\hat\phi),\ f_r=F_r,\ \rho_{v,out}=\max(\rho_v,0);\ \ \psi_s=\tfrac12(2\min(f_i+f_g,\tfrac12))^{1/m}+\tfrac12\max(1-(2\min(f_r,\tfrac12))^{1/m},0),\ \phi=\tfrac{f_i}{\max(f_i+f_g,\psi_{min})},\\&\frac{\rho_i\epsilon_\phi}{\epsilon_\rho\rho_{vs}(T_{lo})}\le\delta_a\le\epsilon_t,\ \ \frac{\eta_c}{\delta_a}\le\delta_w\le\delta_{max},\ \ \Delta\mathcal M\le\delta_a\rho_{v,max}V_p,\ \ \Delta\mathcal M_0\le\rho_i\Big[A_{ic}\tfrac{\xi_g+\ell_s^2\kappa_{g,max}}{2}+\delta_wV_{i0}\Big],\ \ c_\xi h_{cap}\le\xi_g\le\tfrac{2(\epsilon_0-\delta_w)V_{i0}}{A_{ic}}-\ell_s^2\kappa_{g,max}\end{aligned}
$$

Graded SymPy form:

```
(-Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi_c(phi(x, y, z, t)) + (delta_a - phi_c(phi(x, y, z, t)) + 1)*rho_v(x, y, z, t)), t) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), x) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), y) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), z), -Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi_c(phi(x, y, z, t)))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi_c(phi(x, y, z, t)) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi_c(phi(x, y, z, t)))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi_c(phi(x, y, z, t)) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi_c(phi(x, y, z, t)))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi_c(phi(x, y, z, t)))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi_c(phi(x, y, z, t)) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(delta_a - phi_c(phi(x, y, z, t)) + 1)*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi_c(phi(x, y, z, t)))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi_c(phi(x, y, z, t)) + c_r*rho_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1)), t), -(2*Min(1/2, Max(0, psi_s(x, y, z, t))))**m_sh/2 + S_sh(psi_s(x, y, z, t)) - Max(0, 1 - (2 - 2*Max(1/2, Min(1, psi_s(x, y, z, t))))**m_sh)/2, -(2 - 2*Max(1/2, Min(1, psi_s(x, y, z, t))))**m_sh/2 + F_r(psi_s(x, y, z, t)) - Max(0, 1 - (2*Min(1/2, Max(0, psi_s(x, y, z, t))))**m_sh)/2, phi_c(phi(x, y, z, t)) - Min(1, Max(0, phi(x, y, z, t))), -S_sh(psi_s(x, y, z, t))*phi_c(phi(x, y, z, t)) + f_i(x, y, z, t), -(1 - phi_c(phi(x, y, z, t)))*S_sh(psi_s(x, y, z, t)) + f_g(x, y, z, t), -F_r(psi_s(x, y, z, t)) + f_r(x, y, z, t), rho_vout(x, y, z, t) - Max(0, rho_v(x, y, z, t)), -(2*Min(1/2, f_g(x, y, z, t) + f_i(x, y, z, t)))**(1/m_sh)/2 + psi_s(x, y, z, t) - Max(0, 1 - (2*Min(1/2, f_r(x, y, z, t)))**(1/m_sh))/2, -f_i(x, y, z, t)/Max(psi_min, f_g(x, y, z, t) + f_i(x, y, z, t)) + phi(x, y, z, t), delta_a - eps_t, -delta_a + eps_phi*rho_i/(eps_rho*rho_vs(T_lo)), -delta_max + delta_w, -delta_w + eta_c/delta_a, Delta_M - V_p*delta_a*rho_vmax, Delta_M0 - rho_i*(A_ic*(ell_s**2*kappa_gmax + xi_g)/2 + V_i0*delta_w), ell_s**2*kappa_gmax + xi_g - V_i0*(-2*delta_w + 2*eps_0)/A_ic, c_xi*h_cap - xi_g)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of the physical water mass by $\delta_a$ (kept in the model; reported as a bound) | $\|\Delta\mathcal M\|\le\delta_a\rho_{v,max}V_p$: per unit ice mass $6.8\times10^{-12}$ (193 K) to $5.4\times10^{-8}$ (273 K) at $\delta_a=10^{-2}$; zero without ice. |
| Slower vapor transients in gas from $\delta_a$ (kept) | Error at most $\delta_aA/e=3.7\times10^{-3}A$, lasting $\ell_p^2/D_v\approx5$ to $9\,\mu$s; steady states and the interface jump are exact. |
| Mismatch between contract mass $\int\psi m$ and conserved storage $\int wm_\delta$ from $\delta_w$ | $\delta_w\int(1-\psi)m_\delta$: relative $\le\delta_w=10^{-6}$ where $\psi\ge\tfrac12$; inside grains $m_\delta=(1+\delta_a)\rho_v$ only. |
| Chain-rule time discretization drift in bulk ice | $\le\rho_i\epsilon_\phi^2/\delta_a^2=3\times10^{-24}$ kg m$^{-3}$ per step at the S7 tolerance, against $\rho_{vs}(193\,\mathrm K)=6.1\times10^{-7}$; zero for a storage-difference discretization (S6). |
| Rasterization of the gridded $f_{ice,0}$ onto the mesh | Not part of S13; it depends on the input grid, which is not specified here. It is of order the voxel staircase of S049 and should be measured by the initial-state test. |
| Round-off of the inverse map | Measured at most $8.2\epsilon_{mach}$ relative for $\psi_s$ and $0.5\epsilon_{mach}$ for $\phi$; tolerances stated as $16\epsilon_{mach}$ and $2\epsilon_{mach}$. |

## Questions

- {'to': 'foreman', 'text': "The S063 answer is not in my inputs. I reconstructed what it refers to from S043-S050 and the statement: delta_a = a floor on the gas factor of the vapor storage only; the 'psi-based contract' = fractions from psi = S_m(psi_s) instead of w; the 'cancellation-free S_m' = the Max-grouped form of S9; options (a) = finer h within the 4.10 cap, (c) = a known limit. If S063 defined any of these differently, please pass its answer."}
- {'to': 'foreman', 'text': 'Finding for the code-generator step (S6): if F0 = -d_t(storage) is turned into a time discretization by the chain rule with new-time coefficients, a bulk-ice node is not exactly mass-conserving in discrete time. After a phi dip u it leaves an error -u^2 (rho_i - rho_v)/delta_a^2. In a test with delta_a = 1e-4 and 1e-9 dips, this drove rho_v negative. A storage-difference discretization ((storage^{n+1} - storage^n)/dt) is exact. Which does the generator use? If it uses the chain rule, the S7 tolerance (\|phi error\| <= 6.7e-14, i.e. an absolute R_phi tolerance of 1.3e-13) must be enforced.'}
- {'to': 'foreman', 'text': 'The phi tolerance that the delta_a lower bound assumes is tight: eps_phi <= eps_rho delta_a rho_vs(193.15 K)/rho_i = 6.7e-14 at delta_a = eps_t = eps_rho = 1e-2. If the solver cannot reach an absolute R_phi tolerance of about 1.3e-13 at 193 K, delta_a must rise (up to 0.1 by accepting a 10% change in the microsecond gas transients), or eps_rho must be relaxed for bulk-ice nodes, where f_g = 0 and no test reads rho_v. Please confirm the tolerances.'}
- {'to': 'foreman', 'text': 'Under the value rule, option (c) applies for typical wetted pores: e_0 = 2.8% at A_ic/V_i0 = 0.2 per um and 7.1% at 0.5 per um, against eps_0 = 1e-2. A mass-preserving rescale of phi_0 near walls would remove this error, but it is outside options (a) and (c). Should a later step derive it?'}
- {'to': 'foreman', 'text': 'Sources: only passing claims are cited: murphy_2005_322a-c001 and -c002 (S061), and massman_1998_f7c2-c001 and -c007 (S060). S050 cited massman_1998_f7c2-c020, which does not exist in S060, and c009 fails its quote check; neither is used here. The Fourteau (S055) passing claims (c001-c004, c006-c009) give a constant D_0 = 2e-5 m^2/s with no T law, so they serve only as a cross-check of the Massman value at 258 K, not as a model number. My own parts: the delta_a regularization and its bounds, the clamp, the Max-grouped S_m and F_r, the contract and inverse, the delta_w bounds, the initial-ice bound and the tightening rule. The tolerances are my choices (A5).'}

