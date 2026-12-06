# 20261124-110337_S016_derive

Run `20261124-115638_20261124-110337_S016_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the energy equation of chosen candidate C, with the fixed grain field psi, per unit volume (J m^-3 s^-1), in section 6 conservation form, with F1 the heat flux (W m^-2) and T in degrees C. Show in small graded steps: (1) the heat capacity per unit volume as the volume-fraction sum of the rho c of ice, gas and grain (section 4), using the S013 fractions. State the difference from the current model's blended density times blended specific heat; (2) the effective conductivity across ice, gas and grain, with grain conduction; (3) the latent-heat term, tied to the same ice production rate as the S013/S014 water equation and the S015 phi equation, so that energy is conserved exactly through phase change; (4) that T is determined at every point, including inside the grain; (5) any parameter that depends on eps, named and derived from eps and constants in parameters.json, combining only same-form constants; (6) the reduction at psi=1 to the current Kaempfer & Plapp / Moure & Fu heat equation, with the differences stated. Cite claim IDs and equation numbers and pages, marked 'equation, not quote-checked'. Invent no values. If a grain property is missing from parameters.json, record it as a question. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi$ | given fixed grain field psi(x,y,z), 1 in pore, 0 in grain; written without t so that d_t psi = 0 (as in S013-S015) | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t); ice volume fraction is psi*phi | 1 | 0.5 | introduced |
| $T$ | temperature T(x,y,z,t), degrees C as in the solver; differences of T are in K | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) (used only in step S6, the tie to the S014 water equation) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $C_i$ | volumetric heat capacity of ice rho_i c_i (parameters.json C_i) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air rho_a c_a (parameters.json C_a) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of the grain material (parameters.json C_g, user choice, basalt) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json k_i) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json k_a) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | thermal conductivity of the grain material (parameters.json k_g, user choice, basalt) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L$ | latent heat of sublimation per unit mass (parameters.json L_sub) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_a$ | density of air (parameters.json rho_a); used only for the comparison with the blended rho c | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature of the run, used as the enthalpy reference T_ref (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $c_i$ | specific heat of ice, C_i/rho_i (comparison only) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_a$ | specific heat of air, C_a/rho_a (comparison only) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $f_{ice}$ | ice volume fraction psi*phi | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction psi*(1-phi) | 1 | 0.5 | introduced |
| $f_{grain}$ | grain volume fraction 1-psi | 1 | 0 | introduced |
| $C(\psi,\phi)$ | heat capacity per unit volume, volume-fraction sum psi phi C_i + psi(1-phi) C_a + (1-psi) C_g | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | effective thermal conductivity, volume-fraction sum psi phi k_i + psi(1-phi) k_a + (1-psi) k_g | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $\rho(\phi)$ | current model's blended density phi rho_i + (1-phi) rho_a (comparison only) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $c(\phi)$ | current model's blended specific heat phi c_i + (1-phi) c_a (comparison only) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.5e+03 | introduced |
| $H$ | enthalpy per unit total volume, C(psi,phi)(T+T_abs0-T0) - L rho_i psi phi (vapor and air at T_0 as zero) | $\mathrm{J\,m^{-3}}$ | -1.3e+09 | introduced |
| $\mathbf q$ | physical conductive heat flux -k grad T | $\mathrm{W\,m^{-2}}$ | 10 | introduced |
| $F_1^E$ | solver flux of the energy equation, k grad T = -q | $\mathrm{W\,m^{-2}}$ | 10 | introduced |
| $R_E$ | residual of the energy equation (result) | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\dot m$ | ice production rate per unit total volume psi rho_i d_t phi (S013 S6, S014 storage) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $R_r$ | S014 regularized water residual psi rho_i d_t phi + d_t rho_v - div(psi(1-phi) D_v grad rho_v) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $H'$ | enthalpy with vapor reference L: C(T-T_ref) + L rho_v (= H + L W_r) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $n$ | coordinate normal to a flat ice surface, from ice into gas | $\mathrm{m}$ | 1e-06 | introduced |
| $L_{sg}$ | Kaempfer & Plapp latent heat per unit volume of ice, rho_i L | $\mathrm{J\,m^{-3}}$ | 2.6e+09 | introduced |
| $\Phi$ | Kaempfer & Plapp phase field 2 phi - 1 | 1 | 0 | introduced |
| $\phi_a$ | Moure & Fu air fraction, 1 - phi | 1 | 0.5 | introduced |
| $a_s$ | time-integrator shift d(d_t u)/du, order 1/Delta t | $\mathrm{s^{-1}}$ | 1 | introduced |
| $\delta$ | undershoot of phi below 0 (numerical) | 1 | 0.0001 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order; brief section 4).
- **A2.** A2: Candidate C (S012) with the fractions $\psi\phi$, $\psi(1-\phi)$, $1-\psi$ and $\partial_t\psi=0$. The water equation is S014's, whose ice production rate is $\dot m=\psi\rho_i\partial_t\phi$, and the $\phi$ equation is S015's.
- **A3.** A3: Each phase stores sensible heat $C_p(T-T_{ref})$ with constant $C_p$ from parameters.json. The enthalpy of vapor and air is zero at $T_{ref}$, and ice holds $-\rho_iL$ per unit volume at $T_{ref}$, with $L$ constant. The sensible heat of the vapor itself is not included: no vapor heat capacity is in parameters.json.
- **A4.** A4: $T_{ref}=T_0$ (parameters.json T0, $-20\,^\circ$C), so the sensible-heat exchange term vanishes at the temperature of all existing experiments.
- **A5.** A5: Local thermal equilibrium: one temperature for ice, gas and grain at every point. The conductivity is the volume-fraction (parallel) mean, as in K&P Eq. 27 and M&F Eq. 13, and there is no contact resistance at the grain surface.
- **A6.** A6: Moure & Fu time scaling $\xi_T=1$ (as in S013 to S015); the solver integrates implicitly with a shift $a_s>0$.

## Derivation

### S1. Heat capacity as the volume-fraction sum

Brief section 4 asks for the heat capacity per unit volume as the volume-fraction sum of the phases' $\rho c$. With the S013 fractions $f_{ice}=\psi\phi$, $f_{gas}=\psi(1-\phi)$, $f_{grain}=1-\psi$, this gives $C(\psi,\phi)$. At $\psi=1$ it differs from the current model's blended density times blended specific heat by $\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)$, which is zero in the bulk phases and largest at $\phi=1/2$, where $\rho(\phi)c(\phi)/C=0.767$.

$$
C(\psi,\phi)=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g,\qquad C\big|_{\psi=1}-\rho(\phi)c(\phi)=\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)
$$

*Uses:* given, A2. *Operation:* sum of phase rho c times volume fractions; subtract the blended product. *Checked by:* `check_s1` in `scratch/check.py`: S1: f_ice+f_gas+f_grain = 1; C(psi=1) - rho(phi)c(phi) = phi(1-phi)(rho_i-rho_a)(c_i-c_a): True; at phi=1/2: C = 9.0132e+05, rho c = 6.9118e+05, ratio rho c / C = 0.7668; c_i = 1960.0, c_a = 1044.0 J/kg/K; units of C: joule / kelvin / meter ** 3

### S2. Effective conductivity and heat flux

Heat moves by Fourier conduction in every phase, the grain included (brief section 4; parameters.json k_i, k_a, k_g, defined_by). With one temperature shared by all phases (A5), the conductivity is the same volume-fraction sum, as in Kaempfer & Plapp Eq. 27, p. 7 (kaempfer_plapp_2009-c035, equation, not quote-checked) and Moure & Fu Eq. 13, p. 4 (moure_fu_2024-c011, equation, not quote-checked), now with a grain term. In the solver form the flux is $F_1^E=k\nabla T=-\mathbf q$, in W m$^{-2}$. Unlike the vapor flux, it is not cut off in the grain.

$$
k(\psi,\phi)=\psi\phi k_i+\psi(1-\phi)k_a+(1-\psi)k_g,\qquad \mathbf q=-k\nabla T,\qquad F_1^E=k\nabla T
$$

*Uses:* S1, A5. *Operation:* volume-fraction sum of the phase conductivities; Fourier's law. *Checked by:* `check_s2` in `scratch/check.py`: S2: k limits (ice, gas, grain) = [k_i, k_a, k_g]; flux units watt / meter ** 2; ice-grain 50/50: parallel 1.9950, series 1.9514 W/m/K (rel diff 2.235e-02); ice-air 50/50: parallel 1.1550, series 0.0397

### S3. Enthalpy density with the latent term

Each phase stores sensible heat $C_p(T-T_{ref})$, and ice also holds $-\rho_iL$ per unit volume relative to vapor at $T_{ref}$ (A3). With $T_{ref}=T_0$ (A4) and $T$ in degrees C, $T-T_{ref}=T+T_{abs0}-T_0$. The latent part is $-L$ times the ice mass $\psi\rho_i\phi$. Its time derivative is $-L\dot m$, where $\dot m=\psi\rho_i\partial_t\phi$ is the same ice production rate as in the S013 and S014 water equations and as the $\partial_t\phi$ of the S015 equation.

$$
H=C(\psi,\phi)\,(T+T_{abs0}-T_0)-L\rho_i\psi\phi,\qquad \partial_t(-L\rho_i\psi\phi)=-L\dot m,\ \dot m=\psi\rho_i\partial_t\phi
$$

*Uses:* S1, A3, A4, A2. *Operation:* sum of phase enthalpies times volume fractions. *Checked by:* `check_s3` in `scratch/check.py`: S3: units C (T-T_ref) -> joule / meter ** 3, L rho_i psi phi -> joule / meter ** 3; d_t(-L rho_i psi phi) = -L mdot (mdot of S013/S014): True

### S4. Energy equation in conservation form, expanded

Energy balance is $\partial_tH+\nabla\cdot\mathbf q=0$, which is the solver form $F_0-\nabla\cdot F_1^E$ with $F_0=\partial_tH$. The solver needs $F_0$ in terms of $\partial_tT$ and $\partial_t\phi$, so expand with the product rule and $\partial_t\psi=0$. A middle term $\psi(C_i-C_a)(T-T_0)\partial_t\phi$ appears: it is the change of sensible heat when ice volume turns into gas volume. Without it the equation would not be the time derivative of an energy density. Every term has units of J m$^{-3}$ s$^{-1}$.

$$
R_E=C\,\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\,\partial_t\phi-L\rho_i\psi\,\partial_t\phi-\nabla\cdot(k\nabla T)=\partial_tH-\nabla\cdot F_1^E
$$

*Uses:* S3, S2, A2. *Operation:* product rule on d_t H (d_t psi = 0). *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t H - F0(expanded) = 0: True; C d_tT -> joule / meter ** 3 / second; psi(C_i-C_a)(T-T_ref) d_t phi -> joule / meter ** 3 / second; L rho_i psi d_t phi -> joule / meter ** 3 / second; div(k grad T) -> joule / meter ** 3 / second

### S5. Exact global energy conservation

Integrate $R_E=0$ over the domain and apply the divergence theorem. With periodic or insulated outer boundaries, $\int H$ is constant exactly, through phase change and across grains, for any $\phi$ equation. The check integrates $\partial_x(k\partial_xT)$ over a periodic cell with arbitrary smooth $\psi$, $\phi$, $T$.

$$
\frac{d}{dt}\int_\Omega H\,dV=\oint_{\partial\Omega}k\nabla T\cdot\hat{\mathbf n}\,dS=0\ \text{(periodic or insulated)}
$$

*Uses:* S4. *Operation:* integrate over the domain, divergence theorem. *Checked by:* `check_s5` in `scratch/check.py`: S5: integral over periodic cell of d_x(k d_x T) = 0 => d/dt int H dx = 0

### S6. Latent term tied to the water equation

Add $L$ times the S014 water residual $R_r$. The term $L\rho_i\psi\partial_t\phi$ cancels exactly, giving the form in which vapor carries latent heat $L$ in its storage and in its diffusive flux. This is the analog of Kaempfer & Plapp Eq. 36, p. 7 (kaempfer_plapp_2009-c015, c030, equation, not quote-checked). So the energy is consistent with water exchange: both use the same $\dot m$, and the choice of enthalpy reference (vapor or ice) changes nothing when the water equation holds. The ghost vapor of S014 carries no latent heat in $H$, as S014 Q4 proposed.

$$
R_E+L\,R_r=\partial_t\big[C(T+T_{abs0}-T_0)+L\rho_v\big]-\nabla\cdot\big[k\nabla T+L\,\psi(1-\phi)D_v(T)\nabla\rho_v\big]
$$

*Uses:* S4, A2. *Operation:* add L times R_r and simplify. *Checked by:* `check_s6` in `scratch/check.py`: S6: R_E + L R_r - [d_t(C(T-T_ref) + L rho_v) - div(k grad T + L psi(1-phi) D_v grad rho_v)] = 0: True

### S7. Sharp-interface limit: energy Stefan condition

Integrate $R_E$ (with $\psi=1$) across a flat front, logistic in $n$ and moving at $v_n$ into the gas. The storage $C\partial_tT$ contributes $O(\epsilon)$, and the middle term is zero at $T=T_0$. The latent term integrates to $-L\rho_iv_n$. The remaining flux jump is Kaempfer & Plapp's second Stefan condition, Eq. 8, p. 5 (kaempfer_plapp_2009-c004, c026, equation, not quote-checked), with $L_{sg}=\rho_iL$.

$$
k_i\,\partial_nT\big|_{i}=k_a\,\partial_nT\big|_{a}+\rho_iL\,v_n
$$

*Uses:* S4. *Operation:* integrate across a moving flat front (pillbox), width -> 0. *Checked by:* `check_s7` in `scratch/check.py`: S7: d_t Phi(n - v t) = -v Phi': True; integrated latent term = -L_sub*rho_i*v; k_i dT/dn|_i - (k_a dT/dn|_a + L rho_i v) on the solution: 0 (K&P Eq. 8 with L_sg = rho_i L)

### S8. T is determined everywhere, including in the grain

$C$ and $k$ are bilinear in $(\psi,\phi)$, so on $[0,1]^2$ their extremes are at the corners. There $C\ge C_a>0$ and $k\ge k_a>0$. In the grain, $R_E$ is the heat equation $C_g\partial_tT=\nabla\cdot(k_g\nabla T)$. The $T$ block of the implicit Jacobian, $a_sC$ times the mass matrix plus a positive semidefinite conduction matrix, is therefore positive definite, with no regularization. Caveat: an undershoot $\phi<-7.8\times10^{-4}$ in the gas makes $C\le0$, and $\phi<-8.8\times10^{-3}$ makes $k\le0$ (question).

$$
C\ge\min(C_i,C_a,C_g)=C_a>0,\quad k\ge k_a>0\ \Rightarrow\ J_{TT}=a_sCM+K_k\succ0;\quad R_E\big|_{\psi=0}=C_g\partial_tT-\nabla\cdot(k_g\nabla T)
$$

*Uses:* S1, S2, S4, A6. *Operation:* bound C and k on the unit square; Jacobian of R_E with respect to T. *Checked by:* `check_s8` in `scratch/check.py`: S8: C at (psi,phi) vertices = [2436000.0, 2436000.0, 1400.004, 1801240.0] J/m^3/K, k = [1.7, 1.7, 0.02, 2.29] W/m/K; min C = 1400.0 > 0, min k = 0.020 > 0; phi undershoot at which C = 0: 7.778e-04, k = 0: 8.811e-03; current blended rho = 0 at 1.461e-03; 1D Jacobian (a_s = 1/s): min eig = 1.3986e+06 J/m^3/K/s, min C in sample = 1400.0

### S9. No parameter depends on eps

The residual $R_E$ contains only parameters.json constants: $C_i$, $C_a$, $C_g$, $k_i$, $k_a$, $k_g$, $L$, $\rho_i$, $T_{abs0}$, $T_0$. No phase-field parameter appears, so no $\epsilon$-dependent quantity has to be named here. Same-form check: $C_i$, $C_a$, $C_g$ are all defined by $dE=C\,dT$; $k_i$, $k_a$, $k_g$ by Fourier's law; and $L\rho_i$ is in J m$^{-3}$ like $C\,\Delta T$. The only $\epsilon$-dependent quantities that touch heat, $\tau_\phi$ through $D_{heat}=(k_i/C_i+k_a/C_a)/2$, belong to S015.

$$
\mathrm{params}(R_E)=\{C_i,C_a,C_g,k_i,k_a,k_g,L,\rho_i,T_{abs0},T_0\},\quad \epsilon\notin\mathrm{params}(R_E)
$$

*Uses:* S4. *Operation:* list the free symbols of R_E. *Checked by:* `check_s9` in `scratch/check.py`: S9: the energy equation contains no eps-dependent parameter: free symbols of R_E = ['C_a', 'C_g', 'C_i', 'L_sub', 'T0', 'T_abs0', 'k_a', 'k_g', 'k_i', 'rho_i']

### S10. Reduction at psi = 1, with the differences

Set $\psi=1$. (a) Kaempfer & Plapp Eq. 34, p. 7 (kaempfer_plapp_2009-c029, equation, not quote-checked) with $\Phi=2\phi-1$, linear $C(\Phi)$ and $\kappa(\Phi)$, and $L_{sg}=\rho_iL$, differs only by the conservation term $(C_i-C_a)(T-T_0)\partial_t\phi$. That term is zero at $T_0$ and $6.9\times10^{-4}$ per K of the latent term. (b) Moure & Fu Eq. 31, p. 8 (moure_fu_2024-c032; Eqs. 12 and 13, pp. 3 and 4, c010, c011; equations, not quote-checked), with $\xi_T=1$ and $\phi_a=1-\phi$, uses blended $\rho c$ and the latent source $\rho(\phi)L\partial_t\phi$. It differs by three terms: the heat-capacity difference of S1, the same conservation term, and $(1-\phi)(\rho_i-\rho_a)L\partial_t\phi$, which makes its latent heat half of ours at $\phi=1/2$ and inconsistent with the water equation.

$$
R_E\big|_{\psi=1}-R_{KP34}=(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi,\quad R_E\big|_{\psi=1}-R_{MF31}=\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)\partial_tT+(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-(1-\phi)(\rho_i-\rho_a)L\partial_t\phi
$$

*Uses:* S4, S1, A6. *Operation:* substitute psi = 1 and the K&P / M&F variables; subtract. *Checked by:* `check_s10` in `scratch/check.py`: S10: R(psi=1) - R_KP34 = (C_a*T0 - C_a*T_abs0 - C_a*T(x, y, z, t) - C_i*T0 + C_i*T_abs0 + C_i*T(x, y, z, t))*Derivative(phi(x, y, z, t), t); R(psi=1) - R_MF31 = phi(1-phi)(rho_i-rho_a)(c_i-c_a) d_tT + (C_i-C_a)(T-T_ref) d_t phi - (1-phi)(rho_i-rho_a) L d_t phi: True; (C_i-C_a)/(rho_i L) = 6.920e-04 per K; (rho_i-rho_a)/rho_i = 0.9985

### S11. Result in solver form

Collect S4 with S1 and S2 substituted. $F_0$ contains $T$, $\partial_tT$, $\phi$, $\partial_t\phi$ and $\psi$ only. $F_1^E=k(\psi,\phi)\nabla T$ is minus the physical heat flux, in W m$^{-2}$ (sign as in S013, see questions). This is the residual returned in result_expr.

$$
R_E=\big[\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g\big]\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot\Big(\big[\psi\phi k_i+\psi(1-\phi)k_a+(1-\psi)k_g\big]\nabla T\Big)=0
$$

*Uses:* S4, S1, S2. *Operation:* substitute C and k into S4. *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t H - F0(expanded) = 0: True; all four terms in joule / meter ** 3 / second

## Result

$$
R_E = C(\psi,\phi)\,\partial_t T + \psi\,(C_i-C_a)\,(T+T_{abs0}-T_0)\,\partial_t\phi - L\rho_i\,\psi\,\partial_t\phi - \nabla\cdot\big[k(\psi,\phi)\nabla T\big] = \partial_t H - \nabla\cdot F_1^E = 0,\quad H = C(\psi,\phi)(T+T_{abs0}-T_0) - L\rho_i\psi\phi,\ C=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g,\ k=\psi\phi k_i+\psi(1-\phi)k_a+(1-\psi)k_g,\ F_1^E=k\nabla T
$$

Graded SymPy form:

```
(psi(x, y, z)*phi(x, y, z, t)*C_i + psi(x, y, z)*(1 - phi(x, y, z, t))*C_a + (1 - psi(x, y, z))*C_g)*Derivative(T(x, y, z, t), t) + psi(x, y, z)*(C_i - C_a)*(T(x, y, z, t) + T_abs0 - T0)*Derivative(phi(x, y, z, t), t) - L_sub*rho_i*psi(x, y, z)*Derivative(phi(x, y, z, t), t) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), x), x) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), y), y) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Sensible-heat exchange term $\psi(C_i-C_a)(T-T_0)\partial_t\phi$ | Kept in the result (it is needed for exact conservation). Relative to the latent term it is $(C_i-C_a)\|T-T_0\|/(\rho_iL)=6.9\times10^{-4}$ per K, so about $2\times10^{-3}$ for gradients of a few K, and zero in the isothermal demonstration at $T_0$. |
| Sensible heat stored and carried by the vapor (vapor heat capacity, enthalpy flux $c_{pv}(T-T_0)\mathbf J$) | Vapor storage $\rho_vc_{pv}$ against $C_a=1400$ J m$^{-3}$ K$^{-1}$: with $\rho_{vs}=8.5\times10^{-4}$ kg m$^{-3}$ and $c_{pv}$ of order $10^3$ J kg$^{-1}$ K$^{-1}$ (order of magnitude only; not in parameters.json), it is about $10^{-3}$ of the gas heat capacity. Omitted, not kept: no parameter is available. |
| Temperature dependence of the latent heat (Kirchhoff), $dL/dT=c_{pv}-c_i$ | Over a few K this is about $10^{-3}$ of $L$. The model's effective $dL/dT$ is $C_a/\rho_i-c_i$, through the kept sensible-heat term. |
| Air not conserved: gas volume freed by sublimation fills with air at its sensible heat | This is part of the kept $(C_i-C_a)$ term, and $C_a/C_i=7.8\times10^{-4}$. Air flow and pressure work are outside the brief (still air at 1 atm). |
| Series versus parallel conductivity inside diffuse layers | Kept as parallel (A5). For a flat ice-air layer with flux normal to it, the series value at $\phi=1/2$ is 0.040 against 1.155 W m$^{-1}$ K$^{-1}$, but only within a few $\epsilon$. The resistance error of a layer stack is $O(\epsilon/\ell)$ for layer thickness $\ell$. Ice-grain contrast is small: 2.2% at 50/50. |
| Surface energy of the ice surface in the energy balance ($\gamma$ times area change) | $\gamma\mathcal K/(\rho_iL)\approx0.109\times10^{5}/2.6\times10^{9}\approx4\times10^{-6}$ for $\mathcal K=10^5$ m$^{-1}$. |
| Radiation, convection of air, Dufour effect, thermal contact resistance at grain surfaces | Brief section 4 has conduction in still air. Radiation across pores of about 100 $\mu$m at 253 K is about $4\sigma T^3\ell\approx4\times10^{-4}$ W m$^{-1}$ K$^{-1}$ effective, against $k_a=0.02$, about 2%. Order-of-magnitude estimate only. |

## Questions

- {'text': 'Enthalpy reference: I chose $T_{ref}=T_0$ (A4), which gives the term $\\psi(C_i-C_a)(T+T_{abs0}-T_0)\\partial_t\\phi$. It is required for exact conservation, zero at $-20\\,^\\circ$C, and $6.9\\times10^{-4}$ per K of the latent term. Another $T_{ref}$ (for example $0\\,^\\circ$C) shifts the effective latent heat by about 1.4%. Do you accept $T_0$?', 'to': 'foreman'}
- {'text': "Which latent source does the current code use: Kaempfer & Plapp's $\\rho_iL\\partial_t\\phi$ (Eq. 34 with $L_{sg}=\\rho_iL$) or Moure & Fu's $\\rho(\\phi)L\\partial_t\\phi$ (Eqs. 12, 31)? The reduction difference in S10 depends on it. This model uses $\\rho_iL\\psi\\partial_t\\phi$, the only form consistent with the S014 water equation.", 'to': 'foreman'}
- {'text': 'Sign of $F_1^E$: as in S013, the solver form $F_0-\\nabla\\cdot F_1$ with $F_0=\\partial_tH$ gives $F_1^E=k\\nabla T=-\\mathbf q$, minus the physical heat flux. Do the locked tests read $F_1$ as the physical heat flux (which needs $F_0=-\\partial_tH$, $F_1=-k\\nabla T$)?', 'to': 'foreman'}
- {'text': 'Positivity: an undershoot $\\phi<-7.8\\times10^{-4}$ in the gas makes $C\\le0$, and $\\phi<-8.8\\times10^{-3}$ makes $k\\le0$ (S8). The current blended $\\rho c$ has the same issue at $-1.5\\times10^{-3}$. Should $\\phi$ be clipped to $[0,1]$ inside $C$ and $k$ (non-smooth, which affects the Jacobian check), or left as is?', 'to': 'foreman'}
- {'text': "Conductivity mean: the parallel (arithmetic) mean keeps the reduction to K&P Eq. 27 exact, but it overestimates conduction across a diffuse ice-air layer normal to the flux, an error of $O(\\epsilon/\\ell)$ in the layered conduction test. Is the arithmetic mean accepted, labeled 'consistent, not validated' inside the diffuse layers?", 'to': 'foreman'}
- {'text': "The grain values $k_g=1.7$ W m$^{-1}$ K$^{-1}$ and $C_g=2.436\\times10^6$ J m$^{-3}$ K$^{-1}$ are marked 'typical handbook value (unverified)' in parameters.json. They are used as given; $\\rho_g$ is not needed by the energy equation. Should their source be confirmed with the user (after-run list)?", 'to': 'user'}
- {'text': 'The vapor heat capacity is not in parameters.json, so vapor sensible heat is omitted (A3, about $10^{-3}$ of $C_a$). Confirm that this omission is acceptable.', 'to': 'foreman'}
- {'text': 'Still open from S013 to S015: Moure & Fu $\\xi_T$ (set to 1 here) and $\\psi$ written without $t$. No instructions were found in the input files.', 'to': 'foreman'}

