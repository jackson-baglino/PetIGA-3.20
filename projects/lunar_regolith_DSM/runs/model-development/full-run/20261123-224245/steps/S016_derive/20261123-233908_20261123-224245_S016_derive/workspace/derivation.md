# 20261123-224245_S016_derive

Run `20261123-233908_20261123-224245_S016_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the evolution equation of the ice phase field phi for the chosen smoothed-boundary model (choice.json from S012), and nothing else. Use the S014 water and S015 energy equations, so that the phase-change rate in phi is the same one in their water and latent-heat sources. Steps: (1) Start from the current two-phase phase-field equation (Kaempfer & Plapp 2009 kinetics, Moure & Fu 2024 time scaling). Cite claim IDs, or the printed equation number and page marked 'equation, not quote-checked'. (2) Apply psi-weighting (the smoothed-boundary method) so the equation holds only in pore space. The grain surface enters through psi and grad psi; a prescribed ice-grain contact angle enters as a \|grad psi\| cos(theta) term. Cite the smoothed-boundary or diffuse-solid claims. (3) Drive phi by the supersaturation (rho_v - rho_vs)/rho_vs, so that at equilibrium the ice surface recovers rho_v = rho_vs(T)(1 + d0*kappa) with the known capillary length d0. State how d0 and alpha_c map to the coefficients. (4) End with F0 - div F1 = 0 for the field named phi, with its units stated. (5) Show the reduction at psi = 1, or state each difference. Write each physical coefficient as one named parameter from parameters.json. Use no power law with a symbolic exponent, and no numbers from memory. If rho_vs(T) needs an exponential, use declared functions only. Flag any parameter that may be missing, such as the contact angle.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x, y, z, t): 1 in ice, 0 in gas (choice.json). Ice volume fraction is psi*phi | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x, y, z): 1 in pore, 0 in grain; does not depend on time | 1 | 1 | introduced |
| $\rho_v$ | vapor density in the gas, rho_v(x, y, z, t) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $T$ | temperature T(x, y, z, t) in degrees C (solver convention) | $\mathrm{degC}$ | -20 | introduced |
| $\rho_{vs}(T)$ | declared function: saturation vapor density over flat ice in air at temperature T (degC), the solver's ASHRAE form rho_a*b_vs*p_vs/(p_atm - p_vs), with p_vs(T) = exp(ashrae_K0/(T+T_abs0) + ashrae_K1 + ashrae_K2*(T+T_abs0) + ashrae_K3*(T+T_abs0)**2 + ashrae_K4*(T+T_abs0)**3 + ashrae_K5*log(T+T_abs0)) Pa. At -20 C it equals parameters.json rho_vs | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $p_{vs}(T)$ | saturation vapor pressure over ice (ASHRAE law in parameters.json; T+T_abs0 taken as a number in K) | $\mathrm{Pa}$ | 103 | introduced |
| $\tau$ | phase-field relaxation time of the current model (parameters.json tau_sub); carries the kinetic coefficient, and through it alpha_c | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\epsilon$ | interface parameter of the current model (parameters.json eps); equilibrium profile (1+tanh(s/(2 eps)))/2 | $\mathrm{m}$ | 8.58e-07 | introduced |
| $d_0$ | capillary length at T_0 (parameters.json d0) | $\mathrm{m}$ | 1.02e-09 | introduced |
| $\cos\theta$ | cosine of the ice-grain contact angle theta (measured through the ice). NOT in parameters.json: it must be added as cos(theta) = cos(90 deg) = 0 | 1 | 0 | introduced |
| $\theta$ | equilibrium (Young) contact angle of ice on grain, measured through the ice (parameters.json theta, 90 degrees) | $\mathrm{rad}$ | 1.57 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_{vs}(T_0)$ | parameters.json value of the saturation vapor density at T_0 (used only in the mapping and reduction steps) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\alpha_{code}$ | coupling rate of the current model, lambda_c/tau (parameters.json alpha_src) | $\mathrm{s^{-1}}$ | 7.82e+05 | introduced |
| $\alpha_c$ | condensation coefficient (parameters.json alpha_c) | 1 | 0.001 | introduced |
| $\beta'$ | Hertz-Knudsen kinetic coefficient in KP scaled (u) units, (1/alpha_c) sqrt(2 pi m_w/(k_B T_0)) (parameters.json beta) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\beta_\sigma$ | kinetic coefficient in supersaturation units, (rho_i/rho_vs) beta' (KP Eq. 11 beta) | $\mathrm{s\,m^{-1}}$ | 7.94e+06 | introduced |
| $m_w$ | mass of one water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json) | $\mathrm{K}$ | 273 | introduced |
| $\rho_a$ | density of air (parameters.json), used in rho_sat | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio in the ASHRAE humidity ratio (parameters.json b_vs) | 1 | 0.62 | introduced |
| $p_{atm}$ | air pressure (parameters.json) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $K_0$ | ASHRAE coefficient 0 (T in K) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_1$ | ASHRAE coefficient 1 | 1 | 22.2 | introduced |
| $K_2$ | ASHRAE coefficient 2 | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 (multiplies ln of T in K) | 1 | 0.692 | introduced |
| $\Phi$ | Kaempfer-Plapp phase field, +1 ice, -1 air; Phi = 2 phi - 1 (intermediate) | 1 | 0 | introduced |
| $W$ | Kaempfer-Plapp interface width; W = sqrt(2) eps (intermediate) | $\mathrm{m}$ | 1.21e-06 | introduced |
| $\tau_{KP}$ | Kaempfer-Plapp relaxation time, 2 tau (intermediate) | $\mathrm{s}$ | 1.17e+04 | introduced |
| $\lambda$ | Kaempfer-Plapp coupling constant (intermediate) | 1 | 1.14e+09 | introduced |
| $a_1$ | KP asymptotic constant (5/8) sqrt(2), Eq. 37 | 1 | 0.884 | introduced |
| $\Delta u$ | KP driving force u - u_eq(T) = (rho_v - rho_vs(T))/rho_i in the gas (intermediate) | 1 | 1e-09 | introduced |
| $\lambda_c$ | coupling constant of the 0-1 form, 4 lambda = tau alpha_code (intermediate) | 1 | 4.58e+09 | introduced |
| $\sigma$ | supersaturation (rho_v - rho_vs(T))/rho_vs(T) (intermediate) | 1 | 0.001 | introduced |
| $\Lambda$ | coupling constant in supersaturation units, 5 eps/d0 (intermediate) | 1 | 4.23e+03 | introduced |
| $g'(\phi)$ | phi(1-phi)(1-2phi), the derivative of the double well phi^2(1-phi)^2/2 (intermediate) | 1 | 0 | introduced |
| $h(\phi)$ | coupling function phi^2(1-phi)^2 (intermediate) | 1 | 0.0625 | introduced |
| $\phi_0(s)$ | equilibrium profile (1+tanh(s/(2 eps)))/2 across a flat interface, s the distance into ice (intermediate) | 1 | 0.5 | introduced |
| $s$ | signed distance normal to the ice surface, positive into ice | $\mathrm{m}$ | 1e-06 | introduced |
| $\kappa$ | curvature of the ice surface, positive for convex ice (KP convention) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf{n}_\Gamma$ | unit normal of the grain surface, pore to grain, -grad psi/\|grad psi\| | 1 | 1 | introduced |
| $F_0$ | non-flux part of the phi residual | 1 | 0 | introduced |
| $\mathbf{F}_1$ | flux part of the phi residual, psi eps^2 grad phi | $\mathrm{m}$ | 0.4 | introduced |
| $R$ | residual of the phi equation, F0 - div F1 | 1 | 0 | introduced |
| $R_{cur}$ | residual of the current model's phi equation (A3), intermediate | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, about $-20\,^\circ$C (work order). The saturation density is the solver's ASHRAE form in parameters.json.
- **A2.** A2: The grain field $\psi$ is fixed in time, $\partial_t\psi=0$ (brief section 4).
- **A3.** A3: The current model's $\phi$ equation is KP Eq. 33 in the 0-1 variable with $W=\sqrt2\epsilon$, $\tau=$ tau_sub and coupling $\tau\alpha_{code}(\rho_v-\rho_{vs}(T))/\rho_i$. I inferred this from parameters.json (the eps band, alpha_src $=\lambda/\tau$) and from Moure & Fu Eq. 1; I did not see the code. Support: $4\lambda_{KP}$ from KP Eq. 37 equals alpha_src·tau_sub to 7 digits.
- **A4.** A4: The sharp-interface mapping of KP Eqs. 37-38 holds. KP argue it by analogy (claim kaempfer_plapp_2009-c014); here it is confirmed to leading order by the solvability step S7 and by a radial numerical test.
- **A5.** A5: The contact angle is imposed as the geometric wetting condition $\mathbf{n}_\Gamma\cdot\nabla\phi=\|\nabla\phi\|\cos\theta$ ($\theta$ through the ice), with the equilibrium-profile value $\|\nabla\phi\|=\phi(1-\phi)/\epsilon$, entered through the $\|\nabla\psi\|$ term of the smoothed-boundary method.
- **A6.** A6: Following Moure & Fu, the phase-field equation is not time-scaled (claim moure_fu_2024-c035); there is no $\xi$ factor in it.

## Derivation

### S1. Starting equation: Kaempfer & Plapp Eq. 33

The current model's kinetics are those of Kaempfer & Plapp. Their phase-field equation (claim kaempfer_plapp_2009-c013, printed Eq. 33, p. 7; equation, not quote-checked) has $\Phi=+1$ in ice and $-1$ in air, and is driven by $\Delta u=u-u_{eq}(T)$.

$$
\tau_{KP}\,\partial_t\Phi=W^2\nabla^2\Phi+(\Phi-\Phi^3)+\lambda\,\Delta u\,(1-\Phi^2)^2
$$

*Uses:* given. *Operation:* quote the cited equation. *Checked by:* `check_s1` in `scratch/check.py`: S1: KP Eq.33 residual written; fixed points of Phi - Phi^3: [-1, 0, 1]

### S2. Change to the 0-1 ice fraction

Our field $\phi$ runs from 0 (gas) to 1 (ice), so substitute $\Phi=2\phi-1$. Then $\Phi-\Phi^3=-4g'(\phi)$ and $(1-\Phi^2)^2=16h(\phi)$. Dividing by 4 gives the 0-1 form.

$$
\tfrac{\tau_{KP}}{2}\partial_t\phi=\tfrac{W^2}{2}\nabla^2\phi-\phi(1-\phi)(1-2\phi)+4\lambda\,\Delta u\,\phi^2(1-\phi)^2
$$

*Uses:* S1. *Operation:* substitute $\Phi=2\phi-1$, divide by 4. *Checked by:* `check_s2` in `scratch/check.py`: S2: KP(Phi=2phi-1)/4 - [0-1 form] = 0

### S3. Identify the current model's coefficients

The profile $\phi_0=\frac12(1+\tanh(s/(2\epsilon)))$ solves the 0-1 form with $W^2/2=\epsilon^2$. Its 5-95 % band, $5.89\epsilon$, matches parameters.json's description of eps. So $W=\sqrt2\epsilon$, $\tau=\tau_{KP}/2$, $\lambda_c=4\lambda=\tau\alpha_{code}$, and $\Delta u=(\rho_v-\rho_{vs}(T))/\rho_i$. This driving term has the structure of Moure & Fu's sublimation term $\alpha_{sub}\phi_i^2\phi_a^2(\rho_v-\rho_{vs})/\rho_i$ (claim moure_fu_2024-c001, printed Eq. 1, p. 3; equation, not quote-checked). Moure & Fu do not time-scale the phase equations (claim moure_fu_2024-c035), so no $\xi$ factor appears. Check: $4\lambda$ from KP Eq. 37 with these values equals $\alpha_{code}\tau$ to 7 digits.

$$
\tau\,\partial_t\phi=\epsilon^2\nabla^2\phi-\phi(1-\phi)(1-2\phi)+\tau\alpha_{code}\frac{\rho_v-\rho_{vs}(T)}{\rho_i}\phi^2(1-\phi)^2
$$

*Uses:* S2, A3, A6. *Operation:* match the equilibrium profile and the parameters.json coefficients. *Checked by:* `check_s3` in `scratch/check.py`: S3: phi0' - phi0(1-phi0)/eps = 0; eps^2 phi0'' - g'(phi0) = 0; KP profile with W = sqrt(2) eps minus phi0: 0; band = 5.889 eps; 4*lambda_KP = 4.578147e+09, alpha_src*tau_sub = 4.578147e+09, ratio 1.000000; M_sub - eps/(3 tau_sub) = 0

### S4. Saturation vapor density as a declared function

The driving force needs $\rho_{vs}(T)$ at the local temperature. We use the solver's ASHRAE law with parameters.json coefficients, as one declared function $\rho_{vs}(T)$ (rho_sat). Its value at $-20\,^\circ$C reproduces parameters.json rho_vs exactly.

$$
\rho_{vs}(T)=\frac{\rho_a\,b\,p_{vs}}{p_{atm}-p_{vs}},\quad p_{vs}=\exp\!\Big(\tfrac{K_0}{T+T_{abs0}}+K_1+K_2(T+T_{abs0})+K_3(T+T_{abs0})^2+K_4(T+T_{abs0})^3+K_5\ln(T+T_{abs0})\Big)
$$

*Uses:* given, A1. *Operation:* definition from parameters.json. *Checked by:* `check_s5` in `scratch/check.py`: S5: rho_sat(-20 C) = 8.4868527712e-04 kg m^-3 (p_vs = 103.3236 Pa); parameters.json rho_vs = 8.4868527712e-04; rel diff 0.0e+00; d ln rho_sat/dT at -20 C = 0.0961 per K

### S5. Drive by supersaturation; d0 sets the coupling

Write $\Delta u=(\rho_{vs}/\rho_i)\sigma$ with $\sigma=(\rho_v-\rho_{vs}(T))/\rho_{vs}(T)$. The coupling becomes $\Lambda=\lambda_c\rho_{vs}/\rho_i$. KP Eq. 37 ($d_0'=a_1W/\lambda$, claim kaempfer_plapp_2009-c015, p. 8; equation, not quote-checked), with $d_0'=d_0\rho_{vs}/\rho_i$ (claim kaempfer_plapp_2009-c008, Eq. 25), gives $\Lambda=4a_1\sqrt2\,\epsilon/d_0=5\epsilon/d_0$. This needs only eps and d0, and it equals $\alpha_{code}\tau\rho_{vs}(T_0)/\rho_i$ at $T_0$.

$$
\tau\alpha_{code}\frac{\rho_v-\rho_{vs}}{\rho_i}=\Lambda\sigma,\qquad \Lambda=4a_1\frac{\sqrt2\,\epsilon}{d_0}=\frac{5\epsilon}{d_0}
$$

*Uses:* S3, S4, A4. *Operation:* rescale the driving variable; substitute KP Eq. 37. *Checked by:* `check_s4` in `scratch/check.py`: S4: lambda_c (rho_v - rho_vs)/rho_i - Lambda sigma = 0; 4 a1 W/d0 with W = sqrt2 eps = 5*eps/d0; 5 eps/d0 = 4227.863273, alpha_src tau_sub rho_vs/rho_i = 4227.863273, rel diff 2.22e-16

### S6. Pore-space equation driven by supersaturation

Substitute S5 into S3. This is the equation that must hold inside the pore ($\psi=1$).

$$
\tau\,\partial_t\phi=\epsilon^2\nabla^2\phi-\phi(1-\phi)(1-2\phi)+\frac{5\epsilon}{d_0}\,\sigma\,\phi^2(1-\phi)^2
$$

*Uses:* S3, S5. *Operation:* substitution of S5 into S3. *Checked by:* `check_s10` in `scratch/check.py`: S10 (pore part): psi*pore - [R + wetting + eps^2 grad psi.grad phi] = 0

### S7. Gibbs-Thomson recovered at equilibrium

For a slightly curved interface moving slowly, expand about $\phi_0$. Multiply by $\phi_0'$ and integrate across the interface (solvability), using $\int\phi_0'^2ds=1/(6\epsilon)$ and $\int h\,\phi_0'ds=1/30$. This gives $\sigma=d_0\kappa+\beta_\sigma v_n$ with $\beta_\sigma=\tau d_0/\epsilon^2$ (sharp interface). At equilibrium ($v_n=0$), $\rho_v=\rho_{vs}(T)(1+d_0\kappa)$, the KP condition (claim kaempfer_plapp_2009-c001, Eq. 11). A radial 2D run (in units of $\epsilon$, $\tau$, $R_0=20\epsilon$) keeps the radius fixed for $\sigma=d_0/R_0$, and it shrinks or grows otherwise.

$$
\sigma=d_0\kappa+\frac{\tau d_0}{\epsilon^2}v_n\;\xrightarrow{v_n=0}\;\rho_v=\rho_{vs}(T)\,(1+d_0\kappa)
$$

*Uses:* S6. *Operation:* solvability condition: multiply by $\phi_0'$ and integrate over $s$. *Checked by:* `check_s6` in `scratch/check.py`: S6: int phi0'^2 ds = 1/(6*e); int h phi0' ds = 1/30; sigma_eq = 5*e*kappa/Lambda -> d0*kappa; beta_sharp = d0*tau_sub/e**2. check_s13: sigma = 0, 0.8, 1.0, 1.2 d0/R0 -> R(t=100 tau) = 14.113, 18.862, 20.008, 21.142 eps

### S8. How alpha_c maps to tau

$\alpha_c$ enters only through the kinetic coefficient: $\beta'=\alpha_c^{-1}\sqrt{2\pi m_w/(k_BT_0)}$ (parameters.json beta) and $\beta_\sigma=(\rho_i/\rho_{vs})\beta'$. The sharp-interface relation of S7 then gives $\tau=\epsilon^2\beta_\sigma/d_0=5764$ s. parameters.json tau_sub is 1.6 % larger, which is the thin-interface correction of KP Eq. 39 (claim kaempfer_plapp_2009-c017) applied by the code. We use tau_sub as given.

$$
\tau\simeq\frac{\epsilon^2}{d_0}\frac{\rho_i}{\rho_{vs}}\frac{1}{\alpha_c}\sqrt{\frac{2\pi m_w}{k_BT_0}}=5764\ \mathrm{s}\quad(\text{tau\_sub}=5858\ \mathrm{s})
$$

*Uses:* S7, A4. *Operation:* invert $\beta_\sigma=\tau d_0/\epsilon^2$ and evaluate. *Checked by:* `check_s7` in `scratch/check.py`: S7: (1/alpha_c) sqrt(2 pi m_w/(k_B T0)) = 7.333374 s/m; parameters.json beta = 7.333259; beta_sigma = 7.9408e+06 s/m; sharp tau = 5763.77 s; tau_sub = 5858.01 s; tau_sub/tau_sharp = 1.0164

### S9. psi-weighting (smoothed-boundary method)

The smoothed-boundary method reformulates an equation so that it is solved in an arbitrarily shaped domain (claim chadwick_2018_c8fb-c003), solved everywhere in the domain (claim chadwick_2018_c8fb-c014), by weighting with the domain field, as in Chadwick Eq. 16 (claim chadwick_2018_c8fb-c010, p. 5; equation, not quote-checked). Multiply S6 by $\psi$, which is fixed in time.

$$
\psi\tau\,\partial_t\phi=\psi\epsilon^2\nabla^2\phi-\psi\phi(1-\phi)(1-2\phi)+\psi\frac{5\epsilon}{d_0}\sigma\phi^2(1-\phi)^2
$$

*Uses:* S6, A2. *Operation:* multiply by $\psi$. *Checked by:* none (Multiplication by a factor; checked together with S10 and S12 in check_s10.)

### S10. Product rule on the gradient term

Move $\psi$ inside the divergence. This leaves a term in $\nabla\psi$ that lives only on the grain surface, where the boundary condition enters, as for the $|\nabla\psi|$ term of Chadwick Eq. 16.

$$
\psi\epsilon^2\nabla^2\phi=\nabla\cdot(\psi\epsilon^2\nabla\phi)-\epsilon^2\nabla\psi\cdot\nabla\phi=\nabla\cdot(\psi\epsilon^2\nabla\phi)+\epsilon^2|\nabla\psi|\,\mathbf{n}_\Gamma\cdot\nabla\phi
$$

*Uses:* S9. *Operation:* product rule $\psi\nabla^2\phi=\nabla\cdot(\psi\nabla\phi)-\nabla\psi\cdot\nabla\phi$. *Checked by:* `check_s8` in `scratch/check.py`: S8: psi eps^2 lap phi - [div(psi eps^2 grad phi) - eps^2 grad psi.grad phi] = 0

### S11. Contact-angle condition on the grain

A geometric wetting condition makes the ice surface meet the grain at the angle $\theta$ (claim zhang_2016_4685-c011, cited in choice.json). The DD-type multiplication of a wetting term follows Yang et al. (claims yang_2023_b568-c002, -c007, cited in choice.json). With the ice normal $\mathbf{m}=\nabla\phi/|\nabla\phi|$ at angle $\theta$ through the ice, $\mathbf{n}_\Gamma\cdot\nabla\phi=|\nabla\phi|\cos\theta$. On the equilibrium profile, $|\nabla\phi|=\phi(1-\phi)/\epsilon$. Then $\cos\theta>0$ (wetting) makes $\phi$ rise toward the grain.

$$
\epsilon^2|\nabla\psi|\,\mathbf{n}_\Gamma\cdot\nabla\phi=\epsilon\cos\theta\,|\nabla\psi|\,\phi(1-\phi)
$$

*Uses:* S10, A5. *Operation:* impose $\mathbf{n}_\Gamma\cdot\nabla\phi=\cos\theta\,\phi(1-\phi)/\epsilon$ in the $|\nabla\psi|$ term. *Checked by:* `check_s9` in `scratch/check.py`: S9: n_Gamma.grad phi - cos(theta)|grad phi| = 0; |grad phi| - phi(1-phi)/eps = 0; max |residual| at 20 random points = 0.0e+00; m.d = 0; m.wall_ray = sin(theta) (>0: ice side); angle cos = cos(theta); wetting term at theta=90 deg: 0

### S12. Solver form F0 - div F1 = 0

Substitute S10 and S11 into S9 and move everything to one side. $F_0$ holds the time, bulk, driving and wetting terms; $\mathbf{F}_1=\psi\epsilon^2\nabla\phi$. Every term of $R$ is dimensionless, and $\mathbf{F}_1$ is in m. Dividing by $\tau$ would give the rate form in s$^{-1}$.

$$
R=\underbrace{\psi\tau\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\tfrac{5\epsilon}{d_0}\tfrac{\rho_v-\rho_{vs}(T)}{\rho_{vs}(T)}\phi^2(1-\phi)^2-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)}_{F_0\ [1]}-\nabla\cdot\underbrace{(\psi\epsilon^2\nabla\phi)}_{\mathbf{F}_1\ [\mathrm{m}]}=0
$$

*Uses:* S9, S10, S11. *Operation:* substitution of S10 and S11 into S9, rearranged. *Checked by:* `check_s10` in `scratch/check.py`: S10: psi*pore - [R + eps*ct*|grad psi|phi(1-phi) + eps^2 grad psi.grad phi] = 0; all terms dimensionless; F1 in meter. check_result: result_expr - residual() = 0

### S13. Same phase-change rate as the water and energy equations

In S014 the coefficient of $\partial_t\phi$ in $F_0$ is $\psi(\rho_i-\rho_v)$, and in S015 it is $\psi[(C_i-C_a)(T+T_{abs0}-T_0)-\rho_iL]$. Both act on the same rate $\psi\partial_t\phi$, which this equation fixes. So the ice gained, the vapor removed and the latent heat released all use one rate, with no separate source term to keep consistent.

$$
\rho_i\psi\,\partial_t\phi=\frac{\rho_i}{\tau}\Big[\nabla\cdot\mathbf{F}_1-\big(F_0-\psi\tau\partial_t\phi\big)\Big]
$$

*Uses:* S12, given. *Operation:* solve S12 for $\psi\partial_t\phi$; compare the coefficients in S014 and S015. *Checked by:* `check_s11` in `scratch/check.py`: S11: coefficient of dphi/dt in S014 F0: (rho_i - rho_v)*psi; in S015 F0: ((C_i - C_a)(T + T_abs0 - T0) - L_sub*rho_i)*psi; tau*rate - (div F1 - (F0 - psi tau dphi/dt)) = 0

### S14. Reduction at psi = 1

With $\psi=1$ and $\nabla\psi=0$, the wetting term vanishes and the gradient term is $\epsilon^2\nabla^2\phi$. The only difference from the current equation (S3) is the coupling: $\Lambda/\rho_{vs}(T)$ instead of $\tau\alpha_{code}/\rho_i$. This difference is exactly zero at $T=T_0$. Off $T_0$ the current form gives an effective capillary length $d_0\rho_{vs}(T_0)/\rho_{vs}(T)$, which is off by 9.6 % per K. The new form gives exactly $d_0$, as criterion 3 asks.

$$
R\big|_{\psi=1}-R_{cur}=\Big(\frac{\tau\alpha_{code}}{\rho_i}-\frac{5\epsilon}{d_0\,\rho_{vs}(T)}\Big)(\rho_v-\rho_{vs}(T))\,\phi^2(1-\phi)^2
$$

*Uses:* S12, S3, A3. *Operation:* substitute $\psi=1$, $\nabla\psi=0$; subtract $R_{cur}$. *Checked by:* `check_s12` in `scratch/check.py`: S12: minus stated difference = 0; ratio of couplings (new/current) at -20 C: 1.000000; at -19 C: 0.9088; at -21 C: 1.1012

## Result

$$
R = \psi\,\tau\,\partial_t\phi + \psi\,\phi(1-\phi)(1-2\phi) - \psi\,\frac{5\epsilon}{d_0}\,\frac{\rho_v-\rho_{vs}(T)}{\rho_{vs}(T)}\,\phi^2(1-\phi)^2 - \epsilon\cos\theta\,|\nabla\psi|\,\phi(1-\phi) - \nabla\cdot\left(\psi\,\epsilon^2\nabla\phi\right) = 0,\quad [R]=1,\ [\mathbf{F}_1]=\mathrm{m}
$$

Graded SymPy form:

```
psi(x, y, z)*tau_sub*Derivative(phi(x, y, z, t), t) + psi(x, y, z)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - psi(x, y, z)*(5*eps/d0)*((rho_v(x, y, z, t) - rho_sat(T(x, y, z, t)))/rho_sat(T(x, y, z, t)))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2 - eps*cos_theta*(Derivative(psi(x, y, z), x)**2 + Derivative(psi(x, y, z), y)**2 + Derivative(psi(x, y, z), z)**2)**(1/2)*phi(x, y, z, t)*(1 - phi(x, y, z, t)) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), x), x) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), y), y) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of $d_0$ ($\gamma a^3/(k_BT)$) | $d_0$ is held at its $T_0$ value, as KP do (claim kaempfer_plapp_2009-c009). Relative change is $1/T_0=0.4\,\%$ per K, and zero in the isothermal case. |
| Linearization of $e^{d_0\kappa}$ (KP Eq. 12) to $1+d_0\kappa$ | $d_0\kappa\approx10^{-3}$ for a 1 $\mu$m radius; the dropped term is of order $(d_0\kappa)^2\approx10^{-6}$. |
| Thin-interface corrections to the kinetic coefficient | Not dropped: they are contained in tau_sub, which is 1.6 % above the sharp-interface value $\epsilon^2\beta_\sigma/d_0$ (S8). |
| Use of the equilibrium profile $\|\nabla\phi\|=\phi(1-\phi)/\epsilon$ in the wetting term | Error of order $\epsilon\kappa$ and $\tau v_n/\epsilon$ (KP claim kaempfer_plapp_2009-c020 requires both to be small). The term is exactly zero for $\theta=90^\circ$ in any case. |
| Finite width of the $\psi$ layer (smoothed-boundary approximation) | The boundary condition is exact in the sharp $\psi$ limit. The error is confined to the $\psi$ layer, of relative order (layer width)/(pore size). |
| Anisotropy of $d_0$ and of the kinetic coefficient | Both are isotropic in KP and in the current model (claim kaempfer_plapp_2009-c010). |

## Questions

- Missing parameter: the equation needs $\cos\theta$, not $\theta$ in degrees. Please add cos_theta = cos(90 deg) = 0 to parameters.json, or allow a declared cos function. With $\theta=90^\circ$, the wetting term is exactly zero.
- Not blocking: where $\psi=0$ (inside grains), every term of $R$ vanishes, so $\phi$ has no equation there (S014 has the same degeneracy for $\rho_v$). Should model.json replace $\psi\tau\partial_t\phi$ by $\tau\partial_t\phi$, which freezes $\phi$ in the grain and leaves equilibria unchanged but slows the kinetics by $1/\psi$ in the $\psi$ layer? Or should it use another regularization?
- Please confirm the stated difference: the coupling is $(5\epsilon/d_0)(\rho_v-\rho_{vs}(T))/\rho_{vs}(T)$, so that $d_0$ is exact at every $T$. The current form $\tau\alpha_{code}(\rho_v-\rho_{vs}(T))/\rho_i$ is identical at $-20\,^\circ$C but differs by 9.6 % per K under a temperature gradient.
- Note: model.json must declare rho_sat(T) (the ASHRAE form in S4, which takes the log of T+T_abs0 as a number in K). parameters.json beta (7.333259 s/m) differs from $\alpha_c^{-1}\sqrt{2\pi m_w/(k_BT_0)}$ = 7.333374 s/m by $1.6\times10^{-5}$ relative, probably a rounding of a constant in the code. The result does not use beta directly.
- Note: I did not see the current code. The identification in A3 rests on parameters.json and on a 7-digit match of alpha_src·tau_sub with KP Eq. 37. The Yang et al. and Zhang claims are cited through choice.json, because their claims files were not in my inputs.

