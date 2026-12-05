# 20261125-201254_S225_derive

Run `20261205-092708_20261125-201254_S225_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from S202 (now in inputs, with its definitions of G_lim, tau_phi and G_n) plus the S221, S223 and S224 changes. Derive the change to the relaxation term w_b*tau_phi*(d_t phi + G_lim) that S224's solvability argument (S4-S7) shows is the only term able to hold the cap's free surface off Gibbs-Thomson in the 90 deg undercut wedge (RP_CA_90_undercut fails). Answers to S224's questions: Q2: no test data can be pulled and locked tests cannot be rerun with extra outputs. Declare R_lim and tau_phi as derived model outputs. Treat both branches (a nonzero slope-weighted R_lim, or a creeping state from tau_phi), and make the change remove whichever branch the derivation cannot rule out. Q3: agents do not see the test's boundary conditions. The wedge and free-surface supersaturations differ, so derive a result that holds whether the outer boundaries are closed, held at a vapor density or periodic. Show that the lifted contact line re-wets under the kinetic law with Gibbs-Thomson, and that the no-gas contact is exact and the only stable state from 20 to 160 deg (keep the S223 film removal). Also show: stored water exactly conserved; the S221 leak bound held at the coarsest declared mesh; contact angle recovered; fields within bounds; the passing tests undisturbed; the 0.8M unknown cap respected. If no change works, name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S202 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $\Delta F_0$ | change to the relaxation term w_b tau_phi (phi_t + G_lim) of the phi equation derived in this step (zero) | 1 | 0 | introduced |
| $R_{lim}$ | derived model output (diagnostic): limiter share of the phi residual, w_b tau_phi G_lim | 1 | 0 | introduced |
| $w_b$ | phi relaxation weight of S200 S6 (S202 function); 1 where S_g = 1 | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s (S202 function); declared as a derived model output | $\mathrm{s}$ | 100 | introduced |
| $\tau_{S041}$ | S041 relaxation time W^2 (rho_i beta_sub + a_e (rho_i - rho_vs) W/D_v)/(rho_vs d_0) (S202 function) | $\mathrm{s}$ | 100 | introduced |
| $Q_s$ | fitted travelling-wave ratio 1 + q_2 s^2 + q_4 s^4 + q_6 s^6 + q_8 s^8 at s = s_bar (S202 function) | 1 | 1 | introduced |
| $\bar s$ | C1-smoothed clipped tilt lambda_c U_s (S202 function) | 1 | 0.0045 | introduced |
| $G_{lim}$ | growth limiter Max(0, eps_v rho_vs/Max(rho_v, rho_fl) - 1) Max(phi_t, 0) (S202 function) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\epsilon_v$ | growth-limiter threshold 1e-3 (S087) | 1 | 0.001 | introduced |
| $\rho_{fl}$ | floor of the limiter denominator eps_rho rho_vs (S202 function) | $\mathrm{kg\,m^{-3}}$ | 1e-09 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S202 field) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice at the local temperature (S202 function) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\rho_b$ | vapor density held at an outer boundary of the test (uniform), if any | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S202 function) | 1 | -0.000165 | introduced |
| $d_0$ | capillary length gamma_iv m_w/(rho_i k_B T_K) at the local temperature (S202 function) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\chi$ | curvature of the ice surface, positive where ice is convex (brief 3.3) | $\mathrm{m^{-1}}$ | 1.5e+05 | introduced |
| $c_g$ | prefactor 30 of the tilt derivative g' = c_g phi^2 (1-phi)^2 (S202 parameter) | 1 | 30 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S202 function) | 1 | 27 | introduced |
| $W$ | ice-gas interface width, W = h_m (S202 resolution length) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\sigma_m$ | model interface energy W^2 int phi_0'^2 dn = sqrt(2) W/6 (S223) | $\mathrm{m}$ | 3.5e-08 | introduced |
| $\delta_a$ | gas-factor floor and regularization 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition) | 1 | 0 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth (brief 3.1) | $\mathrm{m\,s^{-1}}$ | -1e-11 | introduced |
| $I_{lim}$ | slope-weighted integral of R_lim across the interface, int R_lim d_n phi dn | 1 | 0 | introduced |
| $I_\tau$ | interface integral int w_b tau_phi (phi_t + G_lim) d_n phi dn of S224 | 1 | -0.0099 | introduced |
| $n$ | distance along the local normal of the ice-gas interface, increasing into the ice | $\mathrm{m}$ | 1.5e-07 | introduced |
| $s(t)$ | position shift of the travelling interface profile, ds/dt = v_n | $\mathrm{m}$ | 1e-07 | introduced |
| $\phi_0$ | equilibrium interface profile (1 + tanh(n/(sqrt2 W)))/2 | 1 | 0.5 | introduced |
| $E$ | free-energy functional of the steady phi equation (S223 S1) | $\mathrm{m^{3}}$ | 1e-20 | introduced |
| $\mathbf M$ | water conductance tensor divided by D_v (S223 S2), positive definite | 1 | 1 | introduced |
| $D_v$ | vapor diffusivity in air (S202 function) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient (brief 3.1; S202 function) | $\mathrm{s\,m^{-1}}$ | 0.008 | introduced |
| $a_e$ | S041 kinetic constant with projector shift (S202 function) | 1 | 0.55 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $g_w$ | diagnostic output kept from S223: gas-covered wall density (1-phi)\|grad P_m\| | $\mathrm{m^{-1}}$ | 3e+06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The S224 measured values hold for the RP_CA_90_undercut state: $U_s=-1.65\times10^{-4}$ on the cap's free surface, $-2\times10^{-4}$ in the wedge, $d_0\chi=2.03\times10^{-4}$, $d_0/W=8.73\times10^{-3}$ (about $196$ K).
- **A3.** A3: The test is isothermal. Each outer boundary is closed, held at one uniform vapor density $\rho_b$, or periodic.
- **A4.** A4: Locally the free surface is a travelling 1D equilibrium profile $\phi_0(n+s(t))$ with $W\chi\ll1$ (S224 A3); corrections of relative order $W\chi$ and $\lambda_c\|U_s\|$ are dropped.
- **A5.** A5: The S223 band results (S12 to S16: no stationary film, wet wall the unique minimum, linear stability from 20 to 160 degrees) hold for the current model, which is S202 with the S221 and S223 changes.

## Derivation

### S1. Sign and zero set of the growth limiter

I take the S202 definition of $G_{lim}$. Both factors are $\ge0$, so $G_{lim}\ge0$ everywhere. It is nonzero only where $\rho_v<\epsilon_v\rho_{vs}$ (vapor below $10^{-3}$ of saturation) and $\partial_t\phi>0$ at the same time.

$$
G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\rho_{fl})}-1\Big)\max(\partial_t\phi,0)\ge0,\qquad G_{lim}\ne0\iff\rho_v<\epsilon_v\rho_{vs}\ \wedge\ \partial_t\phi>0
$$

*Uses:* given. *Operation:* inspection of the S202 function $G_{lim}$; sign of a product of two Max(0, .) factors. *Checked by:* `check_s1` in `scratch/check.py`: min G_lim over 2e5 random states: 0.0 ; nonzero G_lim with rho_v >= eps_v rho_vs or phi_t <= 0: 0 ; first factor at U_s=-1.65e-4: -0.99899983 ; G_lim at measured state for phi_t = -1e-3, 0, 1e-3: [0.0, 0.0, 0.0]

### S2. Branch (a), a nonzero limiter share, is ruled out

S224 S7 needs a slope-weighted mean $\overline{R_{lim}}=\lambda_c(U_s-d_0\chi)\approx-9.9\times10^{-3}$. By S1, $R_{lim}=w_b\tau_\phi G_{lim}\ge0$ because $w_b>0$ and $\tau_\phi>0$. At the measured $U_s=-1.65\times10^{-4}$, $\rho_v=0.99984\,\rho_{vs}\gg\epsilon_v\rho_{vs}$, so $R_{lim}=0$ identically there, whatever $\partial_t\phi$ is.

$$
R_{lim}=w_b\tau_\phi G_{lim}=0\ \text{at}\ U_s=-1.65\times10^{-4},\qquad R_{lim}\ge0\ne-9.9\times10^{-3}
$$

*Uses:* S1, A2. *Operation:* substitution of the measured $U_s$ into S1; sign comparison with S224 S7. *Checked by:* `check_s2` in `scratch/check.py`: lambda_c = 26.99 ; required slope-weighted R_lim = -9.932e-03 ; admissible: R_lim >= 0 -> contradiction: True

### S3. At any steady state the limiter vanishes

With $\partial_t\phi=0$, the factor $\max(\partial_t\phi,0)$ in S1 is zero, so $G_{lim}=0$ for every $\rho_v$. The whole relaxation term is then zero, and the steady $\phi$ residual is the first variation of the energy $E$ of S223 S1. So the relaxation term cannot hold any strictly stationary state off the energy's critical points.

$$
\partial_t\phi=0\ \Rightarrow\ w_b\tau_\phi(\partial_t\phi+G_{lim})=0\ \Rightarrow\ R_\phi=\frac{\delta E}{\delta\phi}
$$

*Uses:* S1. *Operation:* substitution $\partial_t\phi=0$ into the relaxation term. *Checked by:* `check_s1` in `scratch/check.py`: G_lim at phi_t = 0: 0.0 for every sampled state (the factor Max(phi_t, 0) is zero); the rest is S223 S1 (checked there)

### S4. Steady vapor is uniform for closed, held or periodic boundaries

At a steady state the water equation is $\nabla\cdot(D_v\mathbf M\nabla\rho_v)=0$ (isothermal). I multiply by $\rho_v-\rho_b$ and integrate by parts. The boundary term vanishes on closed parts (zero flux), on held parts ($\rho_v=\rho_b$) and on periodic pairs (they cancel). $\mathbf M$ is positive definite, so $\nabla\rho_v=0$. This extends S223 S2 to all three boundary types of brief 4.11.

$$
0=\int(\rho_v-\rho_b)\nabla\cdot(D_v\mathbf M\nabla\rho_v)dV=-\int D_v\nabla\rho_v\cdot\mathbf M\nabla\rho_v\,dV\ \Rightarrow\ \nabla\rho_v=0
$$

*Uses:* given, A3. *Operation:* multiply by $\rho_v-\rho_b$, integrate over the sample, integration by parts. *Checked by:* `check_s3` in `scratch/check.py`: closed: null dim 1 spread 4.9e-10 ; periodic: null dim 1 spread 5.4e-09 ; held at rho_b: max|rho - rho_b| 1.1e-10 ; held+closed: max|rho - rho_b| 1.5e-10 ; u (M u')' - [(u M u')' - M u'^2] = 0

### S5. The measured state is not stationary: it creeps

S224 reports $U_s=-1.65\times10^{-4}$ on the free surface and $-2\times10^{-4}$ in the wedge. By S4, a steady state has one uniform $U_s$. So the observed stall is not a steady state of the continuous equations: $\partial_t\phi\ne0$ somewhere. Vapor flows down the $\rho_v$ gradient from the free surface to the wedge.

$$
U_s^{free}-U_s^{wedge}=3.5\times10^{-5}\ne0\ \Rightarrow\ \exists\,\partial_t\phi\ne0,\quad \mathbf J_w\ \text{from free surface to wedge}
$$

*Uses:* S4, A2. *Operation:* contradiction between S4 and the two measured values. *Checked by:* none (Logical consequence of S4 (checked) and the two measured values of S224 A5.)

### S6. Relaxation integral of a moving free surface

Locally the free surface is the travelling profile $\phi=\phi_0(n+s(t))$ with $ds/dt=v_n$, so $\partial_t\phi=v_n\partial_n\phi$ ($n$ into the ice, $v_n>0$ for growth). With $w_b=1$ at $S_g=1$, the S224 integral splits into a kinetic part and the limiter part $I_{lim}$.

$$
I_\tau=\tau_\phi v_n\int\phi_0'^2dn+\int R_{lim}\partial_n\phi\,dn=\frac{\tau_\phi\sigma_m}{W^2}v_n+I_{lim}
$$

*Uses:* S1, A4. *Operation:* substitution $\partial_t\phi=v_n\partial_n\phi_0$ into $I_\tau$; integration of $\phi_0'^2$. *Checked by:* `check_s4` in `scratch/check.py`: int phi0'^2 dn = sqrt(2)/(6*W) ; W^2 int phi0'^2 - sigma_m = 0 ; I_tau(G_lim=0) = sqrt(2)*tau*v_n/(6*W) = tau v_n sigma_m / W^2: True

### S7. Kinetic Gibbs-Thomson law of the free surface

I substitute S6 into the S224 S5 balance. The result is the free-surface law the relaxation term enforces. With $c_g=30$ and $I_{lim}=0$ (S2), the offset $U_s-d_0\chi$ equals the kinetic term $d_0\tau_\phi v_n/W^2$.

$$
\frac{c_g}{30}U_s-d_0\chi+\frac{d_0\delta_a\cos\theta}{W}-\frac{d_0\tau_\phi}{W^2}v_n-\frac{d_0}{\sigma_m}I_{lim}=0
$$

*Uses:* S6, given. *Operation:* substitution of S6 into S224 S5; division by $\sigma_m/d_0$. *Checked by:* `check_s5` in `scratch/check.py`: balance*(d0/sigma_m) - R_GT = 0

### S8. Branch (b): tau_phi is at its kinetic value

With $\tau_\phi=\tau_{S041}/Q_s$, the kinetic coefficient of S7 is the Hertz-Knudsen coefficient plus the S041 thin-interface term, divided by $Q_s$. $Q_s\in[1,1.266]$ over the whole clipped tilt range, and $Q_s-1=3.9\times10^{-5}$ at the measured state. So $\tau_\phi$ is not far above its kinetic value: the creep is the kinetic law of brief 3.1 and 3.3, not an anomalous relaxation time.

$$
\frac{d_0\tau_\phi}{W^2}=\frac{\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})W/D_v}{\rho_{vs}Q_s},\qquad 1\le Q_s\le1.266,\ \ Q_s-1=3.9\times10^{-5}
$$

*Uses:* S7, given. *Operation:* substitution of $\tau_\phi=\tau_{S041}/Q_s$; evaluation of $Q_s$ over $\bar s\in[-s_{cap},s_{cap}]$. *Checked by:* `check_s6` in `scratch/check.py`: tau_S041 d0/W^2 identity: 0 (check_s5) ; s_bar range [-0.5000, 0.5000] ; Q_s range [1.0000, 1.2660] ; tau_phi/tau_S041 in [0.7899, 1.0000] ; measured x_s = -4.453e-03, Q_s - 1 = 3.88e-05

### S9. The free surface sublimates at the kinetic rate

With the measured offset $U_s-d_0\chi=-3.68\times10^{-4}$, S7 and S8 give $v_n<0$: the free surface sublimates, and its vapor goes to the wedge (S5). At the test temperature near $-77\,^\circ$C, 1 $\mu$m of motion takes $6\times10^4$ s at $\alpha_c=1$ and $3\times10^7$ s at $\alpha_c=10^{-3}$. On a test time scale this looks like a stall.

$$
v_n=\frac{\rho_{vs}Q_s\,(U_s-d_0\chi)}{\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})W/D_v}<0
$$

*Uses:* S7, S8, A2. *Operation:* solve S7 for $v_n$; evaluation over the temperature and $\alpha_c$ ranges. *Checked by:* `check_s7` in `scratch/check.py`: T=-80 C a=0.001: v_n=-2.93e-14 m/s, 1 um in 3.4e+07 s ; T=-80 C a=1: -1.59e-11 m/s, 6.3e+04 s ; T=-40 C a=0.001: -6.26e-12, 1.6e+05 s ; a=1: -3.76e-09, 2.7e+02 s ; T=0 C a=0.001: -2.75e-10, 3.6e+03 s ; a=1: -1.79e-07, 5.6 s

### S10. The lifted contact line re-wets under the kinetic law

By S3 and S4, every steady state is a critical point of $E$ with uniform $U_s$. By S223 S12 and S13, no open film or wedge is such a point from 20 to 160 degrees, and the wet wall is the unique minimum. So an open wedge cannot stop. Every moving interface point obeys S7, the kinetic law with Gibbs-Thomson. The wedge is a vapor sink (S5), so ice deposits there and the wedge closes at that rate.

$$
\{\text{steady states}\}\subset\Big\{\frac{\delta E}{\delta\phi}=0,\ \nabla U_s=0\Big\}\ \Rightarrow\ \text{no open wedge at rest};\quad \text{motion: }U_s=d_0\chi+\frac{d_0\tau_\phi}{W^2}v_n
$$

*Uses:* S3, S4, S5, S7, A5. *Operation:* combination of S3, S4 with S223 S12-S13 (exclusion of open steady wedges); direction of $\mathbf J_w$ from S5. *Checked by:* none (Combination of S3, S4 (checked here) and S223 S12-S14 (checked there). Convergence to the steady set is not proved (no Lyapunov functional of the coupled model is derived); see questions.)

### S11. The change: none; diagnostics declared

Branch (a) is ruled out exactly (S2), and an anomalous $\tau_\phi$ is ruled out (S8). What remains is the kinetic creep of S7, which brief 3.1, 3.3 and requirement 4.2 demand. Removing it would require changing $\tau_\phi$ at $S_g=1$, which would break the kinetics test. So the relaxation term is not at fault and is left unchanged. I declare $R_{lim}$ and $\tau_\phi$ as derived outputs, computed from the fields, as the foreman asked.

$$
\Delta F_0=0,\qquad R_{lim}=w_b\tau_\phi G_{lim},\qquad \tau_\phi=\tau_{S041}/Q_s
$$

*Uses:* S2, S8, S10. *Operation:* definition. *Checked by:* none (Definition; follows from S2 and S8 (both checked).)

### S12. Other requirements are unchanged

The model equations are those of S202 with the S221 $\epsilon_c$ and the S223 $\chi_b$ change, and nothing is added. So stored water and energy stay exactly conserved (S223 S18), and the leak bound holds at the coarsest declared mesh. The no-gas contact stays exact: at $\phi\in\{0,1\}$ at rest, $G_{lim}=0$ by S3. Its stability (S223 S14), the contact angle (S223 S20), the field bounds (S223 S17) and the passing tests are as before. The diagnostics are outputs, not fields, so the unknown count stays 775,376, under the 0.8M cap.

$$
N_{unk}=4(600+2)(320+2)=775376<8\times10^5,\qquad \epsilon_c-\frac{r_{max}(l_g-2h)}{L_c}=-3.46\times10^{-5}<0
$$

*Uses:* S11, S3, given. *Operation:* substitution $\Delta F_0=0$; count of control points; S221 bound at $h=1.8595\times10^{-7}$ m. *Checked by:* `check_s10` in `scratch/check.py`: controls per field 193844 ; 4 fields: 775376 unknowns (cap 800000) ; per process on 8: 96922 ; h=1.5000e-07 n=33 bound 4.650e-05 eps_c - bound = -3.65e-05 ; h=1.8595e-07 n=26 bound 4.463e-05 eps_c - bound = -3.46e-05

### S13. Units of every term

Every term of the free-surface law and $R_{lim}$ is dimensionless, and the kinetic offset of S9 is dimensionless as well.

$$
[R_{lim}]=[d_0\chi]=[d_0\delta_a/W]=[d_0\tau_\phi v_n/W^2]=[d_0I_{lim}/\sigma_m]=1
$$

*Uses:* S7, S9, S11. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: R_lim, d0 chi, d0 delta_a/W, d0 tau v_n/W^2, d0 I_lim/sigma_m: all dimensionless ; kinetic offset: dimensionless

## Result

$$
\Delta F_0=0,\quad R_{lim}=w_b\tau_\phi G_{lim},\quad \tau_\phi=\frac{\tau_{S041}}{Q_s},\quad \frac{c_g}{30}U_s-d_0\chi+\frac{d_0\delta_a\cos\theta}{W}-\frac{d_0\tau_\phi}{W^2}v_n-\frac{d_0}{\sigma_m}I_{lim}=0
$$

Graded SymPy form:

```
(Delta_F0(x, y, z, t), R_lim(x, y, z, t) - w_b(x, y, z)*tau_phi(x, y, z, t)*G_lim(x, y, z, t), tau_phi(x, y, z, t) - tau_S041(x, y, z, t)/Q_s(x, y, z, t), c_g*U_s(x, y, z, t)/30 - d_0(x, y, z, t)*chi(x, y, z, t) + d_0(x, y, z, t)*delta_a*cos_theta/W - d_0(x, y, z, t)*tau_phi(x, y, z, t)*v_n(x, y, z, t)/W**2 - d_0(x, y, z, t)*I_lim(x, y, z, t)/sigma_m)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Thin-interface corrections to the free-surface law (S7) | Relative order $\lambda_c\|U_s\|\approx4.5\times10^{-3}$ and $W\chi\approx2\times10^{-2}$ of the kept terms (S224). |
| Limiter integral $I_{lim}$ (term kept) | Exactly 0 wherever $\rho_v\ge10^{-3}\rho_{vs}$ or $\partial_t\phi\le0$ (S1). It acts only for strong growth into nearly dry gas, which does not occur in this test. |
| Departure of $Q_s$ from 1 (term kept) | $Q_s-1=3.9\times10^{-5}$ at the measured state; at most 0.266 anywhere in the clipped range. |
| $\delta_a$ floor of $F_{wet}$ in the pore (term kept) | $d_0\delta_a\|\cos\theta\|/W\le8.7\times10^{-8}$; exactly 0 at 90 degrees. |
| Grid (Peierls) pinning | At most $5.1\times10^{-6}$ in $U_s$, 1/72 of the measured offset (S224 S6). |

## Questions

- {'to': 'foreman', 'text': "Just as I suspected: the relaxation term is not at fault. $G_{lim}\\ge0$ and $G_{lim}=0$ whenever $\\rho_v\\ge10^{-3}\\rho_{vs}$ or $\\partial_t\\phi\\le0$. So S224's required $\\overline{R_{lim}}\\approx-9.9\\times10^{-3}$ is impossible (S2). An anomalous $\\tau_\\phi$ is also ruled out ($Q_s-1=3.9\\times10^{-5}$, S8). The two measured $U_s$ values cannot both hold at a steady state for closed, held or periodic boundaries (S4, S5). The observed 'stall' is the kinetic creep $v_n<0$ of the free surface: 1 $\\mu$m of motion takes $6\\times10^4$ s at $\\alpha_c=1$ and $3\\times10^7$ s at $\\alpha_c=10^{-3}$ near $-77\\,^\\circ$C. No change to the relaxation term can remove this without breaking requirement 4.2. Does RP_CA_90_undercut demand closure faster than the kinetic law with Gibbs-Thomson? If so, the test's expectation, not the model, needs review by the user.", 'options': ["Compare the test's run time with the kinetic closure time of S9", 'Ask the user whether the undercut test may run at higher T or alpha_c', 'Open a derivation of a Lyapunov functional to prove convergence to the wet state']}
- {'to': 'foreman', 'text': 'S10 shows that no open wedge is a steady state and that motion follows the kinetic Gibbs-Thomson law. It does not prove convergence to the wet state: I derived no Lyapunov functional for the coupled phi-vapor-heat system. Should a later step derive one?'}
- {'to': 'foreman', 'text': 'If the discrete solver truly shows $\\partial_t\\phi=0$ to rounding with the two different $U_s$ values, the cause lies outside the continuous relaxation term. Candidates are the Newton tolerance on the $\\phi$ rows accepting a residual of order $\\tau_\\phi\|v_n\|/W$, or pinning in the band where $w_b=\\delta_w$. The $R_{lim}$ and $\\tau_\\phi$ outputs (and $\\partial_t\\int g_w\\,dV$) would separate these once a rerun is allowed.'}

