# 20261125-201254_S179_derive

Run `20261201-130721_20261125-201254_S179_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Consolidation step for the model file, from S164 plus the S174 and S177 changes. S178's model.json failed the grader on sourcing only: (A) delta_s had no source (S178 declared it as a function, s_cap/100). (B) The functions Kphi_x, Kphi_y, Kphi_z, N_g and x_s depend on a resolution length, but no input derivation names them. Do not change any equation's physics. Derive: (1) delta_s for the C1 smooth s_bar form adopted in S178.Q3. Fix it as a number. Give the largest change it causes (delta_s/4 at the corner), relative to s_cap. Show that it changes nothing over the range of lambda_c*U_s used by the no-grain tests and by the W design range, from -80 C to 0 C and alpha_c from 1e-3 to 1. Give the rule for choosing its value. (2) Write out, under exactly the names Kphi_x, Kphi_y, Kphi_z, N_g and x_s, the grain-side phi flux components, the grain-surface normal and the smooth-form argument as they follow from S174 and S177. For each, name the resolution length it depends on and the step it comes from. Put each number in a named param whose source is this step. State any doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\delta_s$ | half-width of the C1 smoothing band of the tilt clip (new param, source this step S179); value 5e-3 = s_cap/100 | 1 | 0.005 | introduced |
| $\bar s(T_K,\rho_v)$ | C1 smoothed clipped tilt (S177 Q3 form, adopted in S178 Q3) | 1 | 0.3 | introduced |
| $x_s(T_K,\rho_v)$ | argument of the smooth tilt form, lambda_c U_s (S177 Q3 'x') | 1 | 0.3 | introduced |
| $(u)_+$ | positive part Max(u, 0) | 1 | 0.001 | introduced |
| $s_{cap}$ | tilt clip 0.5 (S087, S164 param) | 1 | 0.5 | introduced |
| $\lambda_c(T_K)$ | coupling constant sqrt(2) W/(6 d_0(T_K)) (S087, S164 lam_c) | 1 | 35 | introduced |
| $U_s(T_K,\rho_v)$ | supersaturation rho_v/rho_vs(T_K) - 1 (S164) | 1 | 0.001 | introduced |
| $U_{imax}$ | largest interface supersaturation in a simulation, 0.008 (S087 W bounds, S164 param) | 1 | 0.008 | introduced |
| $T_{hi}$ | warmest temperature of the brief, 273.15 K (S087 T_off) | $\mathrm{K}$ | 273 | introduced |
| $d_0(T_K)$ | capillary length gamma_iv m_w/(rho_i k_B T_K) (brief 3.3, S164) | $\mathrm{m}$ | 1e-09 | introduced |
| $\Delta\bar s_{max}$ | largest change of s_bar caused by the smoothing, at the corner \|x_s\| = s_cap | 1 | 0.00125 | introduced |
| $Q_s(\bar s)$ | fitted travelling-wave ratio polynomial in s_bar (S087, S164) | 1 | 1.27 | introduced |
| $W$ | ice-gas interface width, the resolution length (S087/S164), W = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing (S087), equal to W | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio 2.5e-4 (S174 S15) | 1 | 0.00025 | introduced |
| $S_g(x,y,z)$ | clamped pore indicator Min(Max(pore_mask,0),1) (S164) | 1 | 1 | introduced |
| $P_m(x,y,z)$ | gridded grain geometry input, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\phi(x,y,z,t)$ | ice phase field (S164/S174) | 1 | 0.5 | introduced |
| $T_K(x,y,z,t)$ | temperature in kelvin (S164 field) | $\mathrm{K}$ | 200 | introduced |
| $\rho_v(x,y,z,t)$ | vapor density per unit gas volume (S164 field) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $N_g(x,y,z)$ | regularized squared norm of the grain-surface normal vector grad P_m: \|grad P_m\|^2 + delta_a^2/W^2, the denominator of the S174 projector P | $\mathrm{m^{-2}}$ | 4.5e+13 | introduced |
| $K_{\phi,x}(x,y,z,t)$ | x component of the grain-side phi flux K_g grad phi (S174 S5, S6) | $\mathrm{m}$ | 1e-09 | introduced |
| $K_{\phi,y}(x,y,z,t)$ | y component of the grain-side phi flux K_g grad phi (S174 S5, S6) | $\mathrm{m}$ | 1e-09 | introduced |
| $K_{\phi,z}(x,y,z,t)$ | z component of the grain-side phi flux K_g grad phi (S174 S5, S6) | $\mathrm{m}$ | 1e-09 | introduced |
| $\nabla P_m\cdot\nabla\phi$ | normal projection product grad P_m . grad phi (shorthand only) | $\mathrm{m^{-2}}$ | 1e+12 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief, $T_K\le T_{hi}=273.15$ K (given).
- **A2.** A2: The range of $\lambda_cU_s$ in the W design is $\|U_s\|\le U_{imax}=0.008$ at the interface (S087 W bounds, S164 param) with $W=h_m=0.15\,\mu$m, for all $\alpha_c$ from $10^{-3}$ to 1; S178 itself was not in my inputs, so I take its Q3 form from S177 Q3.

## Derivation

### S1. The C1 smooth tilt form and its three pieces

I write the S177 Q3 form, adopted in S178 Q3, with the argument $x_s=\lambda_cU_s$ and its mirror for negative $x_s$. For $0\le x_s$ it has three pieces: $x_s$, a quadratic band of half-width $\delta_s$ around $s_{cap}$, and the constant $s_{cap}$. Value and slope match at both band ends, so $\bar s$ is C$^1$. The form needs $\delta_s\le s_{cap}$ so that the two corners do not overlap.

$$
\bar s=x_s-\frac{(x_s-s_{cap}+\delta_s)_+^2-(x_s-s_{cap}-\delta_s)_+^2-(-x_s-s_{cap}+\delta_s)_+^2+(-x_s-s_{cap}-\delta_s)_+^2}{4\delta_s},\quad x_s=\lambda_c(T_K)U_s
$$

*Uses:* given. *Operation:* definition (transcription of S177 Q3 with its mirror); one-sided values and slopes at $s_{cap}\pm\delta_s$. *Checked by:* `check_s1` in `scratch/check.py`: outer piece simplifies to s; value and slope jumps at s-D and s+D: 0, 0, 0, 0; second derivative in band -1/(2D); odd symmetry max |f(x)+f(-x)|: 0.0

### S2. Largest change is delta_s/4, at the corner

I subtract the smooth form from the clip $\min(\max(x_s,-s_{cap}),s_{cap})$ on each side of the corner. The difference is a square that rises to $\delta_s/4$ at $|x_s|=s_{cap}$ and is exactly 0 for $|x_s|\le s_{cap}-\delta_s$ and $|x_s|\ge s_{cap}+\delta_s$.

$$
\mathrm{clip}-\bar s=\begin{cases}\frac{(x_s-s_{cap}+\delta_s)^2}{4\delta_s}&s_{cap}-\delta_s\le x_s\le s_{cap}\\\frac{(x_s-s_{cap}-\delta_s)^2}{4\delta_s}&s_{cap}\le x_s\le s_{cap}+\delta_s\\0&\text{otherwise}\end{cases},\quad \Delta\bar s_{max}=\frac{\delta_s}{4}
$$

*Uses:* S1. *Operation:* subtraction of the clip; evaluation at $x_s=s_{cap}$. *Checked by:* `check_s1` in `scratch/check.py`: clip - smooth on [s-D,s]: (-D - X + s)**2/(4*D); on [s,s+D]: (D - X + s)**2/(4*D); at corner: D/4; numeric max |smooth - clip| (s_cap=0.5, delta_s=0.005): 0.00125 at x = 0.5; max |diff| outside |x| in (0.495,0.505): 2.3e-13

### S3. Largest |x_s| in the W design range

$\lambda_c=\sqrt2W/(6d_0)$ with $d_0\propto1/T_K$, so $\lambda_c$ grows with $T_K$ and is largest at $T_{hi}=273.15$ K. It does not depend on $\alpha_c$. The W design takes interface supersaturations up to $U_{imax}=0.008$ for all $\alpha_c$ from $10^{-3}$ to 1. With $W=h_m=0.15\,\mu$m this gives $|x_s|\le0.2126$ at $-80\,^\circ$C and $\le0.3006$ at $0\,^\circ$C.

$$
|x_s|\le x_{max}=\lambda_c(T_{hi})U_{imax}=37.58\times0.008=0.3006<s_{cap}
$$

*Uses:* S1, A1. *Operation:* numeric evaluation of $\lambda_c(T)U_{imax}$ at 193.15, 253.15 and 273.15 K. *Checked by:* `check_s2` in `scratch/check.py`: T=193.15: lambda_c=26.5725, lambda_c*U_imax=0.2126; T=253.15: 34.8270, 0.2786; T=273.15: 37.5785, 0.3006; W coupling bound at T_hi: 2.49e-07 >= W = 1.5e-07

### S4. Upper bound on delta_s: no change in the design range

By S2 the smooth form is exactly the clip wherever $|x_s|\le s_{cap}-\delta_s$. So the design range of S3 is untouched when $\delta_s\le s_{cap}-x_{max}=0.199$. This bound is tighter than $\delta_s\le s_{cap}$ from S1. Inside it, $\bar s=x_s$, so $Q_s$ and $\tau_\phi$ change by exactly 0.

$$
0<\delta_s\le s_{cap}-\lambda_c(T_{hi})U_{imax}=0.1994
$$

*Uses:* S2, S3. *Operation:* combine the zero set of S2 with the range of S3. *Checked by:* `check_s2` in `scratch/check.py`: upper bound on delta_s: s_cap - x_max = 0.19937; delta_s = 0.005 ok: True; max |dQ| for x <= x_max: 0.0

### S5. Value and rule for delta_s

Rule: $\delta_s=s_{cap}/100$, which keeps the S178 choice and is a plain number. It lies 40 times below the S4 bound. Its largest change is $\delta_s/4=1.25\times10^{-3}$, or 0.25% of $s_{cap}$, and it changes $Q_s$ (so $\tau_\phi$) by at most $6.2\times10^{-4}$ relative. That change occurs only for $0.495<|x_s|<0.505$. States beyond the band, for example $|x_s|=3.48$ at $-20\,^\circ$C with $U_s=\pm0.1$ (S177 S17), keep $\bar s=\pm s_{cap}$ exactly. A smaller $\delta_s$ would raise the jump of $\bar s''$, which is $1/(2\delta_s)=100$ here, so I do not take it smaller.

$$
\delta_s=\frac{s_{cap}}{100}=5\times10^{-3},\quad \frac{\Delta\bar s_{max}}{s_{cap}}=\frac{\delta_s}{4s_{cap}}=2.5\times10^{-3},\quad \max\frac{|\Delta Q_s|}{Q_s}=6.2\times10^{-4}
$$

*Uses:* S2, S4. *Operation:* numeric evaluation of the rule. *Checked by:* `check_s2` in `scratch/check.py`: largest change delta_s/4 = 0.00125; relative to s_cap = 0.0025; Q(s_cap)=1.26596, Q(s_cap - delta_s/4)=1.26517, max |dQ|/Q = 6.24e-4

### S6. Grain-surface normal N_g

In S174 S4 the grain-surface normal is $\mathbf g=\nabla P_m$, regularized by the same $\delta_a/W$ floor as $N_{pr}$. I name its regularized squared norm, the denominator of $\mathsf P$, $N_g$. It depends on the resolution length $W$ through $\delta_a^2/W^2$. It equals $\delta_a^2/W^2$ where $\mathbf g=0$, so it never vanishes.

$$
N_g=\Big(\frac{\partial P_m}{\partial x}\Big)^2+\Big(\frac{\partial P_m}{\partial y}\Big)^2+\Big(\frac{\partial P_m}{\partial z}\Big)^2+\frac{\delta_a^2}{W^2},\qquad \mathsf P=\frac{\nabla P_m\nabla P_m^T}{N_g}
$$

*Uses:* given. *Operation:* transcription of the denominator of $\mathsf P$ in S174 S4. *Checked by:* `check_s3` in `scratch/check.py`: N_g at g=0: delta_a**2/W**2

### S7. Grain-side phi flux components Kphi

I multiply the S174 S5 grain-side tensor $\mathsf K_g=W^2(1-S_g)[\mathsf P+\epsilon_d(\mathsf I-\mathsf P)]$ by $\nabla\phi$, using S6. Component $i$ is the normal part plus $\epsilon_d$ times the tangential part. It depends on the resolution length $W$ through $W^2$ and through $N_g$. The S174 S6 flux is $F_1=S_gW^2\nabla\phi+(K_{\phi,x},K_{\phi,y},K_{\phi,z})$, which at $S_g=1$ is the S164 flux.

$$
K_{\phi,i}=W^2(1-S_g)\Big[\frac{\partial_iP_m(\nabla P_m\cdot\nabla\phi)}{N_g}+\epsilon_d\Big(\partial_i\phi-\frac{\partial_iP_m(\nabla P_m\cdot\nabla\phi)}{N_g}\Big)\Big],\ i=x,y,z
$$

*Uses:* S6. *Operation:* matrix-vector product $\mathsf K_g\nabla\phi$, written by components. *Checked by:* `check_s3` in `scratch/check.py`: K_g grad phi - (Kphi_x, Kphi_y, Kphi_z): [0, 0, 0]; Kphi at S_g=1: [0, 0, 0]; S_g W^2 grad phi + Kphi at S_g=1 minus W^2 grad phi: [0, 0, 0]

### S8. Smooth-form argument x_s

The argument of the S1 form is $x_s=\lambda_cU_s$, the quantity clipped in S164 $\bar s$. It depends on the resolution length $W$ through $\lambda_c=\sqrt2W/(6d_0)$. It comes from S177 Q3 (adopted in S178 Q3) and the S087 definition of $\lambda_c$.

$$
x_s=\lambda_c(T_K)U_s(T_K,\rho_v)=\frac{\sqrt2W}{6d_0(T_K)}\Big(\frac{\rho_v}{\rho_{vs}(T_K)}-1\Big)
$$

*Uses:* S1. *Operation:* definition (transcription of the S164 clip argument). *Checked by:* none (Transcription of the S164 s_bar argument; its numbers are checked in check_s2 and its units in check_units.)

### S9. Units of every new quantity

$\delta_s$, $x_s$, $\bar s$ and $s_{cap}$ are dimensionless. $N_g$ is in m$^{-2}$ and $K_{\phi,i}$ is in m, so $\nabla\cdot\mathbf K_\phi$ is dimensionless like every other term of $R_\phi$.

$$
[N_g]=\mathrm{m^{-2}},\quad [K_{\phi,i}]=\mathrm m,\quad [\nabla\cdot\mathbf K_\phi]=[x_s]=[\delta_s]=1
$$

*Uses:* S5, S6, S7, S8. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: {'N_g': '1 / meter ** 2', 'Kphi': 'meter', 'div Kphi': 'dimensionless', 'd_0': 'meter', 'x_s = lambda_c U_s': 'dimensionless', 'delta_s, s_cap': 'dimensionless'}

## Result

$$
\Big(\delta_s-\tfrac{1}{200},\ \ \bar s-\Big[x_s-\frac{(x_s-s_{cap}+\delta_s)_+^2-(x_s-s_{cap}-\delta_s)_+^2-(-x_s-s_{cap}+\delta_s)_+^2+(-x_s-s_{cap}-\delta_s)_+^2}{4\delta_s}\Big],\ \ x_s-\lambda_c(T_K)U_s,\ \ \Delta\bar s_{max}-\tfrac{\delta_s}{4},\ \ s_{cap}-\lambda_c(T_{hi})U_{imax}-\delta_s,\ \ N_g-\big(|\nabla P_m|^2+\delta_a^2/W^2\big),\ \ K_{\phi,i}-W^2(1-S_g)\Big[\frac{\partial_iP_m\,(\nabla P_m\cdot\nabla\phi)}{N_g}+\epsilon_d\Big(\partial_i\phi-\frac{\partial_iP_m\,(\nabla P_m\cdot\nabla\phi)}{N_g}\Big)\Big]_{i=x,y,z}\Big)=0\ \ (\text{entry 5 is}\ \ge0)
$$

Graded SymPy form:

```
(delta_s - 1/200, s_bar(T_K(x, y, z, t), rho_v(x, y, z, t)) - (x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - (pos(x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - s_cap + delta_s)**2 - pos(x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - s_cap - delta_s)**2 - pos(-x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - s_cap + delta_s)**2 + pos(-x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - s_cap - delta_s)**2)/(4*delta_s)), x_s(T_K(x, y, z, t), rho_v(x, y, z, t)) - lambda_c(T_K(x, y, z, t))*U_s(T_K(x, y, z, t), rho_v(x, y, z, t)), Delta_sbar - delta_s/4, s_cap - lambda_c(T_hi)*U_imax - delta_s, N_g(x, y, z) - (Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2), Kphi_x(x, y, z, t) - W**2*(1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z) + epsilon_d*(Derivative(phi(x, y, z, t), x) - Derivative(pore_mask(x, y, z), x)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z))), Kphi_y(x, y, z, t) - W**2*(1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z) + epsilon_d*(Derivative(phi(x, y, z, t), y) - Derivative(pore_mask(x, y, z), y)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z))), Kphi_z(x, y, z, t) - W**2*(1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z) + epsilon_d*(Derivative(phi(x, y, z, t), z) - Derivative(pore_mask(x, y, z), z)*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z))))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of $\bar s$ by the smoothing (term kept) | At most $\delta_s/4=1.25\times10^{-3}$ (0.25% of $s_{cap}$), and so at most $6.2\times10^{-4}$ relative in $Q_s$ and $\tau_\phi$. It is nonzero only for $0.495<\|\lambda_cU_s\|<0.505$, outside the W design range ($\|x_s\|\le0.30$), so 0 there. |
| Rise of $\lambda_c$ above $T_{hi}$ from local temperature excursions | The brief keeps $T<273.15$ K. Even 1 K above it would raise $x_{max}$ by $1/273=0.4\%$, to 0.302, far below $0.495$. |

## Questions

- {'to': 'foreman', 'text': "The no-grain reference tests' values of $\\lambda_cU_s$ are not in my inputs. I showed no change for $\|x_s\|\\le0.495$, which covers the W design range ($\|x_s\|\\le0.30$ for $\|U_s\|\\le U_{imax}=0.008$). I also showed no change for $\|x_s\|\\ge0.505$, which covers far-from-equilibrium states such as $\\pm3.48$ at $-20\\,^\\circ$C. If a reference case holds the interface near $\|U_s\|=s_{cap}/\\lambda_c$ (0.013 to 0.019), the change there is at most $6.2\\times10^{-4}$ in $\\tau_\\phi$. Is that acceptable?"}
- {'to': 'foreman', 'text': 'I read N_g as the scalar regularized squared norm $\|\\nabla P_m\|^2+\\delta_a^2/W^2$ of the grain-surface normal vector $\\nabla P_m$, in m$^{-2}$ (the denominator of the S174 projector, analogous to $N_{pr}$). If S178 used N_g for something else, such as a unit normal component, the model file must match my definition or tell me.'}
- {'to': 'foreman', 'text': "I defined Kphi_x, Kphi_y and Kphi_z as the grain-side part $\\mathsf K_g\\nabla\\phi$ only, so the phi equation's $F_1$ is $S_gW^2\\nabla\\phi$ + Kphi. If S178 folded the pore part $S_gW^2\\nabla\\phi$ into Kphi, the model file must not add it twice."}
- {'to': 'foreman', 'text': "S178's answer and its Q3 text were not in my inputs. I used the form given in S177 Q3 and the value $s_{cap}/100$ that the work order quotes from S178."}

