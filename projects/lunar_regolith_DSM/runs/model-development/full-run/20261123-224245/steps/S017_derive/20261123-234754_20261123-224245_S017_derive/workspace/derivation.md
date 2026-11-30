# 20261123-224245_S017_derive

Run `20261123-234754_20261123-224245_S017_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the evolution equation of the ice phase field phi for the chosen smoothed-boundary model (choice.json from S012), and nothing else. Change from S016, which failed only because the symbol name 'lambda' is reserved: name the coupling constant lambda_c, and use no Python keyword (lambda, in, is, as, etc.) as a name. Make the phase-change rate in phi the same one that appears in the S014 water source and the S015 latent-heat source. Steps: (1) Start from the current two-phase phase-field equation (Kaempfer & Plapp 2009 kinetics, Moure & Fu 2024 time scaling), citing claim IDs or the printed equation number and page, marked 'equation, not quote-checked'. (2) Apply psi-weighting so the equation holds only in pore space. A prescribed ice-grain contact angle enters as a \|grad psi\| cos(theta) term; cite the smoothed-boundary or diffuse-solid claims. (3) Drive phi by the supersaturation (rho_v - rho_vs)/rho_vs, so that equilibrium recovers rho_v = rho_vs(T)(1 + d0*kappa). State how d0 and alpha_c map to the coefficients. (4) End with F0 - div F1 = 0 for the field phi, and state its units. (5) Show the reduction at psi = 1, or state each difference. Write each physical coefficient as one named parameter from parameters.json. Use no power law with a symbolic exponent and no numbers from memory; use only declared functions. Flag any parameter that may be missing, such as the contact angle.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x, y, z, t): 1 in ice, 0 in gas; ice volume fraction is psi*phi (choice.json) | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x, y, z): 1 in pore, 0 in grain; does not depend on time | 1 | 1 | introduced |
| $T$ | temperature T(x, y, z, t) in degrees C (solver convention) | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | vapor density in the gas, rho_v(x, y, z, t) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\rho_{vs}(T)$ | declared function: saturation vapor density over flat ice in air at the local temperature T (degC), the solver's ASHRAE law rho_a b p_vs/(p_atm - p_vs) evaluated at T + T_abs0 kelvin; rho_vsI(T0 - T_abs0) equals parameters.json rho_vs | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\rho_{vs}^{0}$ | parameters.json rho_vs: saturation vapor density over flat ice at T_0 = 253.15 K (a constant) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\tau$ | phase-field relaxation time of the current model (parameters.json tau_sub); it is the KP tau | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\epsilon$ | interface parameter of the current model (parameters.json eps); the KP interface thickness is W = sqrt(2) eps | $\mathrm{m}$ | 8.58e-07 | introduced |
| $\alpha_{src}$ | coupling rate of the current model (parameters.json alpha_src); related to the KP coupling constant by alpha_src = 4 lambda_c/tau (step S6) | $\mathrm{s^{-1}}$ | 7.82e+05 | introduced |
| $\theta$ | equilibrium (Young) contact angle of ice on the grain, measured through the ice (parameters.json theta) | $\mathrm{degree}$ | 90 | introduced |
| $\cos\theta$ | declared function: cosine of an angle given in degrees; cosd(theta) = 0 for theta = 90 degrees | 1 | 0 | introduced |
| $W$ | interface thickness of Kaempfer & Plapp Eq. 33 (intermediate); W = sqrt(2) eps | $\mathrm{m}$ | 1.21e-06 | introduced |
| $\lambda_c$ | dimensionless coupling constant of Kaempfer & Plapp Eq. 33 (written lambda in the paper; intermediate) | 1 | 1.14e+09 | introduced |
| $\phi_{KP}$ | Kaempfer & Plapp phase field, +1 in ice and -1 in air; phi_KP = 2 phi - 1 (intermediate) | 1 | 0 | introduced |
| $u$ | Kaempfer & Plapp reduced water density, Eq. 32 (intermediate) | 1 | 0 | introduced |
| $u_{eq}(T)$ | Kaempfer & Plapp equilibrium value of u at T, [rho_vs(T) - rho_vs(T_0)]/rho_i (intermediate) | 1 | 0 | introduced |
| $\sigma$ | supersaturation (rho_v - rho_vs(T))/rho_vs(T) (intermediate) | 1 | 0.001 | introduced |
| $d_0$ | capillary length (parameters.json d0); used only in the coefficient mapping | $\mathrm{m}$ | 1.02e-09 | introduced |
| $\beta$ | Hertz-Knudsen kinetic coefficient sqrt(2 pi m_w/(k_B T_0))/alpha_c (parameters.json beta); used only in the coefficient mapping | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\alpha_c$ | condensation coefficient (parameters.json alpha_c); enters only through beta | 1 | 0.001 | introduced |
| $a_1$ | Kaempfer & Plapp sharp-interface constant (5/8)sqrt(2), Eq. 37-38 (claim kaempfer_plapp_2009-c015) | 1 | 0.884 | introduced |
| $a_2$ | Kaempfer & Plapp thin-interface constant of Eq. 39; its value is not in the claims or parameters.json | 1 | 1 | introduced |
| $D_v$ | vapor diffusivity in air (parameters.json D_v); used only in the thin-interface mapping | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\kappa$ | curvature of the ice surface, positive for convex ice | $\mathrm{m^{-1}}$ | 1e+04 | introduced |
| $v_n$ | normal velocity of the ice surface (growth positive) | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf{n}_s$ | unit normal of the grain surface from grain into pore, grad psi/\|grad psi\| | 1 | 1 | introduced |
| $\mathbf{m}$ | unit normal of the ice surface pointing into the ice, grad phi/\|grad phi\| | 1 | 1 | introduced |
| $M_{code}$ | phase-field mobility of the current model eps/(3 tau) (parameters.json M_sub); used only to compare: 2 eps^2/tau = 6 eps M_code | $\mathrm{m\,s^{-1}}$ | 4.88e-11 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub); used only in the S015 consistency step | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $F_0$ | time and source part of the phi equation | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\mathbf{F}_1$ | flux of the phi equation, (2 eps^2/tau) psi grad phi | $\mathrm{m\,s^{-1}}$ | 2e-10 | introduced |
| $R$ | residual of the phi equation, F_0 - div F_1 | $\mathrm{s^{-1}}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, about $-20\,^\circ$C (work order; brief section 4).
- **A2.** A2: The grain field $\psi$ is fixed in time ($\partial_t\psi=0$), equal to 1 in the pore and 0 in the grain (brief section 4; choice.json).
- **A3.** A3: Kaempfer & Plapp's approximation that the capillary length may be evaluated at the reference temperature $T_0$ (claim kaempfer_plapp_2009-c009, p. 6) is applied to the prefactor $\rho_{vs}$ of the drive, so the prefactor is $\rho_{vs}^0$ = parameters.json rho_vs.
- **A4.** A4: The ice surface meets the grain at the prescribed Young angle $\theta$ (parameters.json theta), measured through the ice. Near the grain the ice-gas profile is the steady tanh profile of the pore equation, so $\|\nabla\phi\|=\phi(1-\phi)/\epsilon$ (S10).
- **A5.** A5: The interface thickness of the current model is $W=\sqrt2\,\epsilon$. This is inferred from the parameters.json note that the 5-95 % band is about $5.9\epsilon$, and it makes KP Eq. 37 hold exactly with parameters.json d0, rho_vs, rho_i when $\lambda_c=\alpha_{src}\tau/4$ (S6). I did not see the current code.

## Derivation

### S1. Starting equation: Kaempfer & Plapp Eq. 33

The current model's phase-field kinetics are those of Kaempfer & Plapp (2009), Eq. 33, printed on page 7 (claim kaempfer_plapp_2009-c013; equation, not quote-checked). There $\phi_{KP}=+1$ in ice and $-1$ in air. The KP coupling constant is renamed $\lambda_c$. Moure & Fu (2024) do not time-scale the phase equations (claim moure_fu_2024-c035, page 5), so their time scaling does not enter this equation.

$$
\tau\,\partial_t\phi_{KP}=W^2\nabla^2\phi_{KP}+(\phi_{KP}-\phi_{KP}^3)+\lambda_c\,[u-u_{eq}(T)]\,(1-\phi_{KP}^2)^2
$$

*Uses:* given. *Operation:* quote Kaempfer & Plapp Eq. 33 (p. 7). *Checked by:* `check_s1` in `scratch/check.py`: S1: W^2 phi'' + phi - phi^3 for tanh(s/(sqrt2 W)) = 0 ; units tau dphi/dt: dimensionless ; W^2 lap phi: dimensionless ; lambda(u-u_eq): dimensionless

### S2. Rewrite for phi in [0, 1]

The chosen model uses $\phi\in[0,1]$ (choice.json). Substitute $\phi_{KP}=2\phi-1$ and divide by 2. The double well turns into $2\phi(1-\phi)(2\phi-1)$, and the coupling factor $(1-\phi_{KP}^2)^2$ turns into $16\phi^2(1-\phi)^2$.

$$
\tau\,\partial_t\phi=W^2\nabla^2\phi+2\phi(1-\phi)(2\phi-1)+8\lambda_c\,[u-u_{eq}(T)]\,\phi^2(1-\phi)^2
$$

*Uses:* S1. *Operation:* substitute $\phi_{KP}=2\phi-1$, divide by 2. *Checked by:* `check_s2` in `scratch/check.py`: S2: KP33(2phi-1) - 2*[[0,1] form] = 0

### S3. Driving force in the gas

In the gas, KP Eq. 32 gives $u=(\rho_v-\rho_{vs}^0)/\rho_i$ (claim kaempfer_plapp_2009-c012, p. 7). The condition stated with KP Eq. 24 gives $u_{eq}(T)=[\rho_{vs}(T)-\rho_{vs}^0]/\rho_i$ (claim kaempfer_plapp_2009-c007, p. 6). Their difference is the same driving force as in Moure & Fu Eq. 1 (claim moure_fu_2024-c001, p. 3; equation, not quote-checked).

$$
u-u_{eq}(T)=\frac{\rho_v-\rho_{vs}(T)}{\rho_i}
$$

*Uses:* S2. *Operation:* substitute KP Eq. 32 and $u_{eq}$ with $\phi_{KP}=-1$. *Checked by:* `check_s3` in `scratch/check.py`: S3: (u - u_eq) - (rho_v - rho_vs(T))/rho_i = 0

### S4. Drive by the supersaturation

The identity on the left writes the drive as $(\rho_{vs}(T)/\rho_i)\,\sigma$ with $\sigma=(\rho_v-\rho_{vs}(T))/\rho_{vs}(T)$ (KP Eq. 20, claim kaempfer_plapp_2009-c006, p. 6). Then, as KP do for the capillary length (claim kaempfer_plapp_2009-c009, p. 6; A3), the slowly varying prefactor $\rho_{vs}(T)$ is replaced by its value at $T_0$, $\rho_{vs}^0$ (parameters.json rho_vs). With this replacement, equilibrium gives exactly $\sigma=d_0\kappa$ (S5). The factor changed is $\rho_{vs}^0/\rho_{vs}(T)$, which is 1 at $T_0$ and changes by 9.6 % per K.

$$
\frac{\rho_v-\rho_{vs}(T)}{\rho_i}=\frac{\rho_{vs}(T)}{\rho_i}\,\sigma\;\longrightarrow\;\frac{\rho_{vs}^0}{\rho_i}\,\sigma,\qquad \sigma=\frac{\rho_v-\rho_{vs}(T)}{\rho_{vs}(T)}
$$

*Uses:* S3, A3. *Operation:* factor out $\rho_{vs}(T)$; replace the prefactor by its $T_0$ value. *Checked by:* `check_s4` in `scratch/check.py`: S4: identity = 0 ; rho_vs(T0) from ASHRAE law = 0.0008486852771236627 ; parameters.json rho_vs = 0.0008486852771236627 ; d ln rho_vs/dT at T0 = 0.0961 per K

### S5. Gibbs-Thomson and the mapping of d0 and alpha_c

In the sharp-interface limit, KP Eq. 24 with KP Eqs. 37 and 39 (claims kaempfer_plapp_2009-c015, -c017, p. 8; equations, not quote-checked) states the drive as $d_0'\kappa+\beta'v_n$. Here the drive is $(\rho_{vs}^0/\rho_i)\sigma$, and solving for $\sigma$ gives the condition below. It equals $\sigma=d_0\kappa+\beta v_n$ when $\lambda_c$ and $\tau$ take the values shown. At equilibrium ($v_n=0$) this is $\rho_v=\rho_{vs}(T)(1+d_0\kappa)$, as KP Eq. 11 (claim kaempfer_plapp_2009-c001, p. 5) and criterion 3 require. $d_0$ sets $\lambda_c$. $\alpha_c$ enters only through $\beta=\sqrt{2\pi m_w/(k_BT_0)}/\alpha_c$, which sets $\tau$.

$$
\sigma=d_0\kappa+\beta v_n\iff\lambda_c=\frac{a_1W\rho_i}{d_0\rho_{vs}^0},\quad \tau=\frac{W^2\left(D_v\beta\rho_{vs}^0+a_1a_2W\rho_i\right)}{D_v\,d_0\,\rho_{vs}^0}
$$

*Uses:* S2, S4. *Operation:* substitute KP Eqs. 37, 39 into KP Eq. 24 with the S4 drive; solve for $\sigma$, $\lambda_c$, $\tau$. *Checked by:* `check_s5` in `scratch/check.py`: S5: sigma with lambda_c = a1 W rho_i/(d0 rho_vs0): d0*kappa + d0*tau*v_n/W**2 - W*a1*a2*rho_i*v_n/(D_v*rho_vs0) ; tau required: W**2*(D_v*beta*rho_vs0 + W*a1*a2*rho_i)/(D_v*d0*rho_vs0) ; at v_n = 0: sigma = d0*kappa

### S6. Identify W, lambda_c, tau with parameters.json

Take $\tau$ = tau_sub. The parameters.json note on eps (5-95 % band about $5.9\epsilon$) fixes $W=\sqrt2\,\epsilon$: the S2 profile has a band of $5.889\epsilon$. Then the S5 relation for $d_0$ holds exactly with $\lambda_c=\alpha_{src}\tau/4$, so the S2 coupling coefficient is $8\lambda_c/\tau=2\alpha_{src}$. Also $W^2/\tau=2\epsilon^2/\tau=6\epsilon M_{code}$. The S5 relation for $\tau$ is NOT met by tau_sub (see questions); the equation keeps tau_sub as given.

$$
W=\sqrt2\,\epsilon,\quad \lambda_c=\tfrac14\alpha_{src}\tau\;\Rightarrow\;\frac{a_1W}{\lambda_c}=\frac{d_0\rho_{vs}^0}{\rho_i},\quad \frac{8\lambda_c}{\tau}=2\alpha_{src}
$$

*Uses:* S5, given. *Operation:* evaluate with parameters.json values. *Checked by:* `check_s6` in `scratch/check.py`: S6: band/eps = 5.8889 ; a1 W/lambda_c = 9.374971e-16 ; d0 rho_vs/rho_i = 9.374971e-16 ; ratio 1.000000 ; 8 lambda_c/tau = 1.563038e+06 = 2 alpha_src ; 2 eps^2/tau = 2.515702e-16 = 6 eps M_sub ; HK beta 7.333374 vs parameters.json beta 7.333259 ; W^2 beta/d0 = 1.0646e-02 s ; a2-coefficient 8.8870e+01 s ; tau_sub = 5.8580e+03 s ; a2 needed 65.917

### S7. Pore-space equation in parameters.json names

Divide S2 by $\tau$ and substitute S4 and S6. Every coefficient is now a parameters.json value. Every term is in s$^{-1}$.

$$
\partial_t\phi=\frac{2\epsilon^2}{\tau}\nabla^2\phi+\frac{2}{\tau}\phi(1-\phi)(2\phi-1)+2\alpha_{src}\frac{\rho_{vs}^0}{\rho_i}\,\sigma\,\phi^2(1-\phi)^2
$$

*Uses:* S2, S4, S6. *Operation:* divide by $\tau$; substitute S4 and S6. *Checked by:* `check_s7` in `scratch/check.py`: S7: S2/tau (W=sqrt2 eps, lambda_c=alpha_src tau/4) - S7 = 0 ; units: all 1 / second

### S8. psi-weighting (smoothed boundary)

The smoothed-boundary method makes an equation hold only in the region where $\psi>0$ by weighting it with $\psi$ and moving $\psi$ inside the divergence (claims chadwick_2018_c8fb-c003, p. 5; chadwick_2018_c8fb-c010, Eq. 16, p. 5, equation, not quote-checked). Multiply S7 by $\psi$ and use the product rule. A term $\nabla\psi\cdot\nabla\phi$ appears, and it lives only on the grain surface.

$$
\psi\partial_t\phi=\nabla\cdot\Big(\frac{2\epsilon^2}{\tau}\psi\nabla\phi\Big)-\frac{2\epsilon^2}{\tau}\nabla\psi\cdot\nabla\phi+\psi\Big[\frac{2}{\tau}\phi(1-\phi)(2\phi-1)+2\alpha_{src}\frac{\rho_{vs}^0}{\rho_i}\sigma\phi^2(1-\phi)^2\Big]
$$

*Uses:* S7, A2. *Operation:* multiply by $\psi$; product rule $\psi\nabla^2\phi=\nabla\cdot(\psi\nabla\phi)-\nabla\psi\cdot\nabla\phi$. *Checked by:* `check_s8` in `scratch/check.py`: S8: psi lap f - [div(psi grad f) - grad psi . grad f] = 0

### S9. Contact-angle condition on the grain

In the smoothed-boundary method, the $|\nabla\psi|$ term carries the boundary condition on the grain surface (claims chadwick_2018_c8fb-c010, -c013, p. 5). The condition here is the angle $\theta$ between the ice surface and the grain, measured through the ice; its source is the Young angle of the diffuse-solid models (claims oktasendra_2025_acc8-c014, Eq. 20, p. 5; -c034, p. 17). The geometry of a straight ice surface meeting a flat grain gives $\mathbf{m}\cdot\mathbf{n}_s=-\cos\theta$, with $\mathbf{m}$ pointing into the ice and $\mathbf{n}_s=\nabla\psi/|\nabla\psi|$.

$$
\mathbf{n}_s\cdot\nabla\phi=-|\nabla\phi|\cos\theta\;\Rightarrow\;\nabla\psi\cdot\nabla\phi=-|\nabla\psi|\,|\nabla\phi|\cos\theta
$$

*Uses:* S8, A4. *Operation:* geometry of the contact line; write $\nabla\psi=|\nabla\psi|\mathbf{n}_s$. *Checked by:* `check_s9` in `scratch/check.py`: S9: m . t = 0 ; |m| = 1 ; m . bisector = sin(theta/2) ; n_s . grad phi + |grad phi| cos th = 0 ; max |residual| at 12 sample points = 5.9e-126

### S10. |grad phi| from the equilibrium profile

To keep the term local and free of $|\nabla\phi|$, replace $|\nabla\phi|$ by its value on the steady profile of S7, $\phi=\tfrac12[1+\tanh(s/2\epsilon)]$. This is the same profile assumption that the diffuse-solid angle uses (claim oktasendra_2025_acc8-c034, tanh profile condition, p. 17).

$$
|\nabla\phi|=\frac{\phi(1-\phi)}{\epsilon}
$$

*Uses:* S7, A4. *Operation:* evaluate $|\nabla\phi|$ on the steady 1D profile. *Checked by:* `check_s10` in `scratch/check.py`: S10: |dphi/ds| - phi(1-phi)/eps = 0 ; steady residual of S7 bulk terms for this profile = 0

### S11. Wetting term

Substitute S9 and S10 into the boundary term of S8. It becomes a local term in $\phi$, $\psi$ and $|\nabla\psi|$ times $\cos\theta$, as the work order asks. For $\theta<90^\circ$ it adds ice along the grain. At the parameters.json value $\theta=90^\circ$, $\cos\theta=0$, so the term is kept but is zero.

$$
-\frac{2\epsilon^2}{\tau}\nabla\psi\cdot\nabla\phi=\frac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi)
$$

*Uses:* S8, S9, S10. *Operation:* substitution of S9 and S10. *Checked by:* `check_s11` in `scratch/check.py`: S11: substituted boundary term - [-(2 eps/tau)|grad psi| cos(th) phi(1-phi)] = 0 ; cos(theta) at 90.0 deg: 6.123e-17

### S12. Solver form F0 - div F1 = 0

Move all terms to one side. $F_0$ holds the time term, the double well, the supersaturation drive and the wetting term, all in s$^{-1}$. $\mathbf{F}_1=(2\epsilon^2/\tau)\psi\nabla\phi$ is in m s$^{-1}$, so $\nabla\cdot\mathbf{F}_1$ is in s$^{-1}$. $F_0$ uses only $\phi$, $\partial_t\phi$, $T$, $\rho_v$, $\psi$ and $|\nabla\psi|$, and $\mathbf{F}_1$ uses only $\psi$ and $\nabla\phi$ (brief section 6).

$$
R=\underbrace{\psi\partial_t\phi-\frac{2}{\tau}\psi\phi(1-\phi)(2\phi-1)-2\alpha_{src}\psi\frac{\rho_{vs}^0}{\rho_i}\sigma\phi^2(1-\phi)^2-\frac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi)}_{F_0\ [\mathrm{s^{-1}}]}-\nabla\cdot\underbrace{\Big(\frac{2\epsilon^2}{\tau}\psi\nabla\phi\Big)}_{\mathbf{F}_1\ [\mathrm{m\,s^{-1}}]}=0
$$

*Uses:* S8, S11. *Operation:* collect terms; name $F_0$ and $\mathbf{F}_1$. *Checked by:* `check_s12` in `scratch/check.py`: S12: psi*S7 - [R + (2eps^2/tau) grad psi.grad phi + wetting] = 0 ; units: all five terms 1 / second ; F1 units: meter / second (scratch/final.py: final string parsed; final - [psi*S7 - (2eps^2/tau) grad psi.grad phi - wetting] = 0)

### S13. Same phase-change rate as S014 and S015

The ice mass gained per unit volume and time is $\rho_i\psi\partial_t\phi$, where $\psi\partial_t\phi$ is the first term of $F_0$. The S014 water equation stores ice as $\partial_t(\psi\rho_i\phi)$, and the S015 energy equation stores latent heat as $-\partial_t(\rho_iL\psi\phi)$. Both equal this rate times $\rho_i$ or $-\rho_iL$, because $\partial_t\psi=0$. So one rate, set by this equation, drives all three equations, and no separate source term can disagree.

$$
\partial_t(\psi\rho_i\phi)=\rho_i\,\psi\partial_t\phi,\qquad \partial_t(-\rho_iL\psi\phi)=-\rho_iL\,\psi\partial_t\phi
$$

*Uses:* S12, given, A2. *Operation:* product rule with $\partial_t\psi=0$ on the S014 and S015 storage terms. *Checked by:* `check_s13` in `scratch/check.py`: S13: d_t(psi rho_i phi) - rho_i psi d_t phi = 0 ; d_t(-rho_i L psi phi) + L rho_i psi d_t phi = 0 ; S014 water time term contains rho_i psi d_t phi: True

### S14. Reduction at psi = 1

With $\psi=1$ and $\nabla\psi=0$, the wetting term vanishes and $R$ is S7 exactly, which is KP Eq. 33 rewritten. The only difference from the current drive $(\rho_v-\rho_{vs}(T))/\rho_i$ (KP S3, Moure & Fu Eq. 1) is the factor $\rho_{vs}^0/\rho_{vs}(T)$ from S4. It is exactly 1 in the isothermal $-20\,^\circ$C case and about 9.6 % per K away from $T_0$. A second possible difference, a factor 2 in how the code uses $\alpha_{src}$, cannot be settled without the code (questions).

$$
R\big|_{\psi=1}-R_{KP}=-\frac{2\alpha_{src}}{\rho_i}\,\frac{(\rho_v-\rho_{vs}(T))(\rho_{vs}^0-\rho_{vs}(T))}{\rho_{vs}(T)}\,\phi^2(1-\phi)^2
$$

*Uses:* S12, S7, S3. *Operation:* substitute $\psi=1$, $\nabla\psi=0$; subtract the S2/S3 form. *Checked by:* `check_s14` in `scratch/check.py`: S14: R(psi=1) - S7 = 0 ; our drive / [(rho_v - rho_vs(T))/rho_i] = rho_vs0/rho_vsT ; R(psi=1) - KP33[0,1] = -2*alpha_src*(rho_v - rho_vsT)*(rho_vs0 - rho_vsT)*(phi - 1)**2*phi**2/(rho_i*rho_vsT)

## Result

$$
R=\psi\,\partial_t\phi-\frac{2}{\tau}\,\psi\,\phi(1-\phi)(2\phi-1)-2\alpha_{src}\,\psi\,\frac{\rho_{vs}^{0}}{\rho_i}\,\frac{\rho_v-\rho_{vs}(T)}{\rho_{vs}(T)}\,\phi^2(1-\phi)^2-\frac{2\epsilon}{\tau}\,|\nabla\psi|\cos\theta\,\phi(1-\phi)-\nabla\cdot\Big(\frac{2\epsilon^2}{\tau}\,\psi\,\nabla\phi\Big)=0\quad[\mathrm{s^{-1}}],\qquad \mathbf{F}_1=\frac{2\epsilon^2}{\tau}\psi\nabla\phi\ [\mathrm{m\,s^{-1}}]
$$

Graded SymPy form:

```
psi(x, y, z)*Derivative(phi(x, y, z, t), t) - 2/tau_sub*psi(x, y, z)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(2*phi(x, y, z, t) - 1) - 2*alpha_src*psi(x, y, z)*(rho_vs/rho_i)*((rho_v(x, y, z, t) - rho_vsI(T(x, y, z, t)))/rho_vsI(T(x, y, z, t)))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2 - 2*eps/tau_sub*(Derivative(psi(x, y, z), x)**2 + Derivative(psi(x, y, z), y)**2 + Derivative(psi(x, y, z), z)**2)**(1/2)*cosd(theta)*phi(x, y, z, t)*(1 - phi(x, y, z, t)) - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), x), x) - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), y), y) - Derivative(2*eps**2/tau_sub*psi(x, y, z)*Derivative(phi(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of the drive prefactor ($\rho_{vs}(T)$ replaced by $\rho_{vs}^0$, S4) | This is what makes equilibrium give exactly $\rho_v=\rho_{vs}(T)(1+d_0\kappa)$. It changes the kinetic prefactor relative to the current model by $\rho_{vs}^0/\rho_{vs}(T)-1\approx0.096$ per K (check_s4). It is zero in the isothermal $-20\,^\circ$C case and about 10-30 % for a few K across the domain. It is kept in the result as a stated difference, not dropped. |
| Replacing $\|\nabla\phi\|$ by its equilibrium-profile value $\phi(1-\phi)/\epsilon$ in the wetting term (S10) | Exact for the steady tanh profile. A moving front deforms the profile by a relative amount of order $\tau v_n/W$ (claim kaempfer_plapp_2009-c020). The term is multiplied by $\cos\theta=0$ at the parameters.json $\theta=90^\circ$, so it contributes nothing in the planned cases. |
| Smoothed-boundary approximation of the grain-surface condition (S8-S11) | The boundary condition is imposed across the diffuse $\psi$ layer rather than on a sharp surface. The error is confined to that layer, of order its width relative to the pore size. Chadwick et al. report an artifact near sharp corners (claim chadwick_2018_c8fb-c047). |
| Anisotropy of $d_0$ and $\beta$ | Kaempfer & Plapp take both isotropic (claims kaempfer_plapp_2009-c010, -c026), as the current model does. |
| Thin-interface correction ($a_2$ term of KP Eq. 39) | Not dropped: it is part of the $\tau$ mapping (S5). Its size relative to the $\beta$ term is $a_1a_2W\rho_i/(D_v\beta\rho_{vs}^0)\approx8.4\times10^{3}\,a_2$ with parameters.json values (check_s6), so it dominates $\tau$. It does not change the form of the equation. |
| Moure & Fu time scaling | Nothing is dropped: Moure & Fu do not scale the phase equations (claim moure_fu_2024-c035). |

## Questions

- Factor 2 on alpha_src (please confirm). From KP Eq. 33 with $W=\sqrt2\epsilon$, the KP $d_0$ relation (Eq. 37) holds exactly when $\lambda_c=\alpha_{src}\tau/4$. That gives a coupling coefficient of $2\alpha_{src}$ in the $\phi\in[0,1]$ equation (S6). If the current code instead uses $\alpha_{src}$ itself as the coefficient of $\phi^2(1-\phi)^2(\rho_v-\rho_{vs})/\rho_i$, as in Moure & Fu Eq. 1, the two differ by a factor 2, and with $W=\sqrt2\epsilon$ the code's capillary length would be $2d_0$. Which convention does 'lambda/tau' in parameters.json follow?
- tau_sub does not match the KP kinetic mapping. With $\beta=\sqrt{2\pi m_w/(k_BT_0)}/\alpha_c=7.333$ s/m (which matches parameters.json beta), S5 needs $\tau=W^2\beta/d_0+a_2\cdot88.9$ s $=0.0106$ s $+\,88.9\,a_2$ s. tau_sub = 5858 s would need $a_2\approx66$, but KP's $a_2$ is a constant of order one (its value is not in the claims). Also, parameters.json labels beta as 'scaled form (KP beta')', yet its value is the unscaled Hertz-Knudsen $\beta$; the scaled $\beta'=\beta\rho_{vs}/\rho_i$ would be $6.8\times10^{-6}$ s/m. The result uses tau_sub as given, so the interface kinetics are those of the current model, not $\beta$ at $\alpha_c=10^{-3}$. Is tau_sub intended (for example, MF SI Eq. 9 with another convention)?
- Grain interior: where $\psi=0$ and $\nabla\psi=0$, every term of $R$ vanishes, so $\phi$ has no equation there (choice.json open item). Should model.json add a non-degenerate term such as $(1-\psi)\partial_t\phi$? It is not derived here. It would change the kinetics only inside the $\psi$ layer, and it does not affect S014 or S015, which weight $\phi$ by $\psi$.
- Contact angle: parameters.json gives theta = 90 degrees, but no value for $\cos\theta$. The result uses a declared function cosd(theta), cosine in degrees, equal to 0 here. Should model.json carry a parameter cos_theta = 0 instead?
- Not blocking: the constants $a_1=(5/8)\sqrt2$ (claim kaempfer_plapp_2009-c015) and $a_2$ (KP Eq. 39, value not in the claims) enter only the coefficient mapping, not the equation. Claims moure_fu_2024-c015 and -c038 failed their quote check; the derivation does not rest on them. The yang_2023_b568 wetting claims cited in choice.json were not among my inputs, so the wetting term is derived from geometry (S9) and the Chadwick and Oktasendra claims.

