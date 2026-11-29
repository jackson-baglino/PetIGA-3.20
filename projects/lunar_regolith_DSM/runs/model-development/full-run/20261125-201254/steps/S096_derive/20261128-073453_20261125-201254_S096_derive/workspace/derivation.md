# 20261125-201254_S096_derive

Run `20261128-073453_20261125-201254_S096_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Small step: fix the output contract and three provenance numbers for the next model step. Change no law, bound, mesh rule or resolution length. (A) For each field (psi_s, phi, rho_v, T), write its map to the outputs (ice fraction, gas fraction, temperature, vapor density) and its back map, under the field's own name. S093-S095 failed the round trip with relative error 1.0. Suspects: psi_s not recoverable from the fractions; T in C vs K mismatch; a floor, clip or branch selector active in range; a back map returning a constant or grain value. Test ranges: psi_s [3/5, 9/10], phi [1/5, 4/5], T = temp0 +- dT_s/20, rho_v = rho_vs(temp0)(1 +- 1e-3). Check functions: 20 random states, forward then back, worst relative error per field below 1e-10. State each field's grain value; maps finite at pore_mask = 0. (B) Restate with derivation from S087/S091, values written explicitly in result_expr: the 30 in g_tl, ell_st (1.59784e-06 m), ell_sl (2.50819e-06 m). If one cannot be reproduced, say so; do not guess. Use only declared names plus exp, log, sqrt, tanh, sin, cos, Max, Min, Abs, pi; no reserved names, no bare 'e'. result_expr under 6000 characters; checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078/S091) | 1 | 0.7 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S078/S087) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S078) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature in kelvin | $\mathrm{K}$ | 200 | introduced |
| $f_i$ | output f_i(x,y,z,t): local ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | output f_g(x,y,z,t): local gas volume fraction | 1 | 0.3 | introduced |
| $f_r$ | output f_r(x,y,z,t): local grain volume fraction, 1 - f_i - f_g | 1 | 0.3 | introduced |
| $T_{out}$ | output T_out(x,y,z,t): temperature, in kelvin | $\mathrm{K}$ | 200 | introduced |
| $\rho_{out}$ | output rho_out(x,y,z,t): vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $w$ | storage weight delta_w + (1-delta_w) S_m(psi_s) (S087); written out in result_expr, not used as a name | 1 | 0.9 | introduced |
| $S_m$ | sharpened wall indicator S_m(psi_s), product form of S078/S087; written out in result_expr | 1 | 0.9 | introduced |
| $p_w$ | recovered sharpened indicator (f_i + f_g - delta_w)/(1 - delta_w) = S_m(psi_s); written out in result_expr | 1 | 0.9 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 4.0824829 (S087) | 1 | 4.08 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S087 S6) | 1 | 1e-06 | introduced |
| $\ell_s$ | smoothing length of psi_s, sqrt(2 delta_g/kappa_gmax) = 0.6124 um (S087 S8) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, = h = 0.15 um (S087 S8) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 = 75 nm (S087/S049 A5) | $\mathrm{m}$ | 7.5e-08 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature 1/(2.5 um) (S091 S10) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $c_g$ | coefficient of the tilt function g'(phi) = c_g phi^2 (1-phi)^2 (g_tl): the 30 (S087 S2) | 1 | 30 | introduced |
| $b_{min}$ | thinnest grain, neck or pore throat, 5 um (S091 A5 test length) | $\mathrm{m}$ | 5e-06 | introduced |
| $\ell_{st}$ | thin-feature upper bound on ell_s: the ell_s at which a slab of thickness b_min has its 1/2-contour shifted by delta_g | $\mathrm{m}$ | 1.6e-06 | introduced |
| $m_l$ | largest sharpening exponent at which a grain of thickness b_min leaks eps_leak, 16.7213 | 1 | 16.7 | introduced |
| $B_{m_l}$ | integral of sech^m over the real line at m = m_l, sqrt(pi) Gamma(m_l/2)/Gamma((m_l+1)/2) = 0.6222207 | 1 | 0.622 | introduced |
| $B_m$ | integral of sech^m over the real line, sqrt(pi) Gamma(m/2)/Gamma((m+1)/2); 1.3181756 at m = 4.0825 | 1 | 1.32 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio of a grain, 0.01 (S048/S091) | 1 | 0.01 | introduced |
| $\ell_{sl}$ | leak upper bound on ell_s, m_l xi_g | $\mathrm{m}$ | 2.51e-06 | introduced |
| $b$ | thickness of a thin grain or pore slab in the S9/S11 model problems | $\mathrm{m}$ | 5e-06 | introduced |
| $y$ | coordinate normal to a slab, origin at its mid-plane | $\mathrm{m}$ | 1e-06 | introduced |
| $y^*$ | position of the psi_s = 1/2 contour in a slab | $\mathrm{m}$ | 2.4e-06 | introduced |
| $x_b$ | slab thickness in units of xi_g, b/xi_g | 1 | 33.3 | introduced |
| $r_{lk}(x_b,m)$ | leak conductance of a grain slab relative to a gas layer of the same thickness | 1 | 0.01 | introduced |
| $p$ | dummy integration variable for phi in [0,1] | 1 | 0.5 | introduced |
| $P_m$ | pore_mask geometry input, 1 in pore, 0 in grain | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K, differences of order 1 K (task.json, parameters.json). Temperature is in kelvin in the fields and in the outputs.
- **A2.** A2: The S087/S091 values are unchanged: $h=\xi_g=0.15\,\mu$m, $\delta_g=h/2$, $\kappa_{g,max}=1/(2.5\,\mu$m$)$, $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$, $m=\ell_s/\xi_g=4.0825$, $\delta_w=10^{-6}$, $b_{min}=5\,\mu$m, $\epsilon_{leak}=0.01$.
- **A3.** A3: The contract is the S078 S13 one ($f_i=w\phi$, $f_g=w(1-\phi)$, $f_r=1-w$) with the S087 product form of $S_m$; $\psi_s\in[0,1]$ by the maximum principle of its equation.
- **A4.** A4: In the round-trip check, $\Delta T_s=1$ K (the brief's in-sample temperature difference) and $T_0\in\{193.15,233.15,273.15\}$ K, because the work order does not give numbers for temp0 and dT_s.

## Derivation

### S1. Forward maps of the fields

The contract of S078 S13 gives the fractions in terms of the storage weight $w=\delta_w+(1-\delta_w)S_m(\psi_s)$. I write $S_m$ and $w$ out in full in each entry, so no map depends on an intermediate name that a grader might not resolve. $T$ and $\rho_v$ map to themselves, with $T$ in kelvin.

$$
f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ w=\delta_w+(1-\delta_w)(2c)^m\big(1-\tfrac12(2-2d)^m\big),\ c=\min(\max(\psi_s,0),\tfrac12),\ d=\max(\min(\psi_s,1),\tfrac12),\ T_{out}=T,\ \rho_{out}=\rho_v
$$

*Uses:* given. *Operation:* substitute $w(\psi_s)$ and $S_m$ (S087 product form) into the S078 S13 contract. *Checked by:* `check_s1` in `scratch/check.py`: S1: f_i+f_g+f_r-1 = 0 ; f_i+f_g-w = 0 ; S_lo(1/2) = 1/2 ; S_hi(1/2) = 1/2 ; max |product form - branch| on [0,1] = 0.0 ; m = 4.0824829

### S2. psi_s is recoverable: S_m is strictly increasing

The sum $f_i+f_g=w$ does not depend on $\phi$, so $p_w=(f_i+f_g-\delta_w)/(1-\delta_w)=S_m(\psi_s)$. On $(0,1)$, $S_m'>0$ on both branches, so $S_m$ can be inverted there. Each branch inverts in closed form. This answers the first suspect: $\psi_s$ can be recovered from the fractions on $[0,1]$.

$$
S_m'=m(2\psi_s)^{m-1}\ (\psi_s<\tfrac12),\quad S_m'=m(2-2\psi_s)^{m-1}\ (\psi_s>\tfrac12),\quad S_m^{-1}(p)=\tfrac12(2p)^{1/m}\ (p\le\tfrac12),\ 1-\tfrac12(2-2p)^{1/m}\ (p\ge\tfrac12)
$$

*Uses:* S1. *Operation:* differentiate each branch; invert each branch. *Checked by:* `check_s2` in `scratch/check.py`: S2: S(S^-1(q)) - q: lower 0 , upper 0 ; dS lower = m*(2*p)**m/(2*p) ; dS upper = m*(2 - 2*p)**(m - 1) ; float grid step 1e-5: non-increasing steps 7 all at psi_s >= 0.99993

### S3. Back map of psi_s, with clamps on p_w

I join the two branch inverses into one Min/Max expression, the way $S_m$ itself is written. I clamp $p_w$ to $[0,1]$ before the $1/m$ powers. Without the clamp, rounding in a grain ($f_i+f_g$ just below $\delta_w$) gives $p_w<0$, and a negative base raised to $1/m$ is not a real number (NaN in C). This is the floor/branch suspect.

$$
\psi_s=\tfrac12\big(2\min(\max(p_w,0),\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(\min(p_w,1),\tfrac12)\big)^{1/m},\quad p_w=\frac{f_i+f_g-\delta_w}{1-\delta_w}
$$

*Uses:* S2. *Operation:* combine the branch inverses with clamped arguments. *Checked by:* `check_s3` in `scratch/check.py`: S3: lower: p_w - S = 0 ; psi back - psi = 0 ; upper: p_w - S = 0 ; psi back - psi = 0 ; GRAIN (check_grain): p_w = -1.00e-18 < 0: clamped back psi_s = 0.0, unclamped value = complex

### S4. Back maps of phi, T and rho_v

$\phi=f_i/(f_i+f_g)=w\phi/w$ is exact for any $\phi$. It stays finite because $w\ge\delta_w>0$, inside grains too. $T$ and $\rho_v$ are their own outputs, both in SI units ($T$ in K). So the round trip cannot see any C-versus-K offset as long as the harness uses K on both sides.

$$
\phi=\frac{f_i}{f_i+f_g},\qquad T=T_{out}\ [\mathrm K],\qquad \rho_v=\rho_{out}
$$

*Uses:* S1. *Operation:* divide $f_i$ by $f_i+f_g=w$; identity maps. *Checked by:* `check_s3` in `scratch/check.py`: S3: phi back - phi = 0

### S5. Round trip on the test ranges

I parse the result string, lambdify the forward and back entries, and run random states forward and then back. The ranges are $\psi_s\in[3/5,9/10]$, $\phi\in[1/5,4/5]$, $T=T_0\pm\Delta T_s/20$, and $\rho_v=\rho_{vs}(T_0)(1\pm10^{-3})$, with $T_0=193.15,233.15,273.15$ K and $\Delta T_s=1$ K. The worst error is $5\times10^{-15}$, far below $10^{-10}$. In floating point, $\psi_s$ round-trips to $10^{-10}$ only for $3.5\times10^{-4}\lesssim\psi_s\lesssim0.9955$, because $S_m$ saturates near 1.

$$
\max\frac{|\psi_s^{back}-\psi_s|}{\psi_s}=5.2\times10^{-15},\ \max\frac{|\phi^{back}-\phi|}{\phi}=2.1\times10^{-16},\ T,\rho_v:\ 0
$$

*Uses:* S1, S3, S4. *Operation:* numerical composition back(forward(state)). *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: worst rel error per field (60 states, 20 per temp0): {'psi_s': '5.21e-15', 'phi': '2.10e-16', 'T': '0.00e+00', 'rho_v': '0.00e+00'} ; all < 1e-10: True ; RANGE: rel err < 1e-10 for sampled psi_s in [3.49e-04, 0.995594]

### S6. Grain values; maps finite at pore_mask = 0

Deep in a grain ($P_m=0$), $\psi_s\to0$ and $w\to\delta_w$. All maps stay finite there: $f_g=\delta_w(1-\phi)$, and the back maps return $\psi_s$ and $\phi$. Grain values: $\psi_s$ is physical everywhere, the screened-Poisson solution, small but not fixed. $\phi=0$ is a fixed point of $R_\phi$ in the grain interior: $f'(0)=g'(0)=0$, the wetting term vanishes, and the initial map gives 0. $\rho_v$ has no meaning there and keeps its initial value, because storage $\propto\delta_w$ and flux $\propto\psi\to0$. $T$ is physical.

$$
P_m=0:\ \psi_s\to0,\ w=\delta_w,\ f_i=\delta_w\phi=0,\ f_g=\delta_w,\ f_r=1-\delta_w;\ \phi=0,\ \rho_v=\rho_v(t=0),\ T\ \text{physical}
$$

*Uses:* S3, S4, given. *Operation:* evaluate the maps at $\psi_s\in\{0,10^{-300},10^{-12},10^{-3}\}$. *Checked by:* `check_grain` in `scratch/check.py`: GRAIN: psi_s=0, phi=0.0: f_i=0.000e+00 f_g=1.000e-06 f_r=0.999999000 -> back psi_s=0.000e+00 phi=0.000e+00 finite=True ; ... psi_s=0.001, phi=0.3: back psi_s=1.000e-03 phi=3.000e-01 finite=True

### S7. Units of the contract

The fractions and $p_w$ are dimensionless. $T_{out}$ is in K, and $\rho_{out}$ is in kg m$^{-3}$, the same as the fields they copy.

$$
[f_i]=[f_g]=[f_r]=[p_w]=1,\ [T_{out}]=\mathrm K,\ [\rho_{out}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S1, S3, S4. *Operation:* pint evaluation of every term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: f_i dimensionless ; f_g dimensionless ; p_w dimensionless ; T_out kelvin ; rho_out kilogram / meter ** 3

### S8. The 30 in g_tl

The coupling constant $\lambda_c=\sqrt2W/(6d_0)$ (S087 S2) assumes that $g$ rises by exactly 1 from gas to ice. With $g'=c_gp^2(1-p)^2$, this fixes $c_g$ as the inverse of a Beta integral, $B(3,3)=1/30$.

$$
c_g\int_0^1p^2(1-p)^2dp=c_g\Big(\tfrac13-\tfrac24+\tfrac15\Big)=1\ \Rightarrow\ c_g=30,\quad g=10p^3-15p^4+6p^5
$$

*Uses:* given. *Operation:* normalize $g(1)-g(0)=\int_0^1g'\,dp=1$. *Checked by:* `check_g30` in `scratch/check.py`: G30: int_0^1 p^2(1-p)^2 dp = 1/30 ; Beta(3,3) = 1/30 ; c_g = 1/I = 30 ; g =  6*p**5 - 15*p**4 + 10*p**3 ; g(1)-g(0) = 1

### S9. Smoothed indicator across a thin grain slab

For a grain slab of thickness $b$ ($P_m=0$ for $|y|<b/2$, 1 outside), I solve $\psi_s-\ell_s^2\psi_s''=P_m$ with continuous value and slope. The wall is the $\tfrac12$ contour, because $S_m(\tfrac12)=\tfrac12$. Solving $\psi_s(y^*)=\tfrac12$ gives the contour shift $b/2-y^*$. A pore slab gives the same equation by symmetry, $\psi_s\to1-\psi_s$.

$$
\psi_s=e^{-b/2\ell_s}\cosh\frac{y}{\ell_s}\ (|y|<\tfrac b2),\quad y^*=\ell_s\ln\Big(\tfrac12e^{b/2\ell_s}+\sqrt{\tfrac14e^{b/\ell_s}-1}\Big),\quad\text{shift}=\frac b2-y^*
$$

*Uses:* given. *Operation:* solve the 1D screened Poisson problem piecewise and match at $y=b/2$. *Checked by:* `check_thin` in `scratch/check.py`: THIN: ODE residual inside 0 , outside 0 ; jumps at y=b/2: value 0 , slope 0 ; psi_s(y*) - 1/2 = 0 ; (z^2-1) form: 0

### S10. ell_st reproduced

The shift grows with $\ell_s$ and falls with $b$. So the requirement that shift $\le\delta_g$ for every slab with $b\ge b_{min}$ is $\ell_s\le\ell_{st}$, where $\ell_{st}$ makes shift$(b_{min})=\delta_g$. Bisection with $b_{min}=5\,\mu$m and $\delta_g=75$ nm gives 1.5978356 $\mu$m, which matches 1.59784e-06 m to $2.8\times10^{-6}$ relative (the rounding of the stated value).

$$
\frac{b_{min}}{2}-\ell_{st}\ln\Big(\tfrac12e^{b_{min}/2\ell_{st}}+\sqrt{\tfrac14e^{b_{min}/\ell_{st}}-1}\Big)=\delta_g\ \Rightarrow\ \ell_{st}=1.59784\times10^{-6}\,\mathrm m
$$

*Uses:* S9, A2. *Operation:* set shift$(b_{min},\ell_{st})=\delta_g$; bisection in $\ell_{st}$. *Checked by:* `check_ellst` in `scratch/check.py`: ELLST: ell_st = 1.597835599e-6 m ; stated 1.59784e-06 ; rel diff 2.8e-06 ; shift(b_min, ell) increasing in ell: True ; shift(b, ell_st) decreasing in b: True

### S11. Leak law of a thin grain

Inside a grain slab $\psi_s\le\tfrac12$, so $\psi=S_m=\tfrac12(2\psi_s)^m$. Vapor crosses with conductance $D\psi$ in series, so the resistance is $\int dy/\psi$. Divided into the gas-layer resistance $b$, and with $\ell_s=m\xi_g$ and the sech integral extended to infinity, this gives the S049 S9 law. Direct quadrature agrees to $2.4\times10^{-3}$ at $b=2.34\,\mu$m and to $4\times10^{-7}$ at 5 $\mu$m.

$$
r_{lk}=\frac{b}{\int_{-b/2}^{b/2}dy/\psi}\approx\frac{x_b}{m}\frac{2^{m-1}e^{-x_b/2}}{B_m},\qquad B_m=\int_{-\infty}^{\infty}\mathrm{sech}^m s\,ds=\frac{\sqrt\pi\,\Gamma(m/2)}{\Gamma((m+1)/2)}
$$

*Uses:* S9, given. *Operation:* series resistance $\int_{-b/2}^{b/2}dy/\psi$; substitute $\ell_s=m\xi_g$, $x_b=b/\xi_g$; extend $\int\mathrm{sech}^m$ to $\pm\infty$. *Checked by:* `check_leaklaw` in `scratch/check.py`: LEAKLAW: B_m quad = 1.31817557 ; Gamma form = 1.31817557 ; b = 2.342 um: direct 0.010027112, law 0.010002892 ; b = 5.000 um: direct 3.031515e-6, law 3.0315139e-6

### S12. ell_sl reproduced

With $\xi_g$ fixed and $b=b_{min}$ ($x_b=33.33$), the leak grows with $m$. So $r_{lk}\le\epsilon_{leak}$ means $m\le m_l$, that is $\ell_s\le m_l\xi_g$. Bisection gives $m_l=16.72128$ and $B_{m_l}=0.6222207$, so $\ell_{sl}=2.5081919\,\mu$m, which matches 2.50819e-06 m to $7.5\times10^{-7}$.

$$
\frac{b_{min}2^{m_l-1}e^{-b_{min}/2\xi_g}}{\xi_gm_lB_{m_l}}=\epsilon_{leak}\Rightarrow m_l=16.7213,\quad\ell_{sl}=m_l\xi_g=2.50819\times10^{-6}\,\mathrm m
$$

*Uses:* S11, A2. *Operation:* set $r_{lk}(b_{min}/\xi_g,m_l)=\epsilon_{leak}$; bisection in $m_l$; multiply by $\xi_g$. *Checked by:* `check_ellsl` in `scratch/check.py`: ELLSL: x = b_min/xi_g = 33.333333 ; m_l = 16.7212791 ; B_ml = 0.622220725 ; ell_sl = m_l xi_g = 2.50819187e-6 m ; rel diff 7.5e-07 ; leak increasing in m: True

### S13. Collected result

Entries 1-5 are the forward maps and 6-9 are the back maps, each under its field's own name. Entries 10-13 give the parameters the maps use ($m$, $\ell_s$, $\kappa_{g,max}$, $\delta_w$), so the maps evaluate on their own. Entries 14-25 are part B: the 30, $\ell_{st}$ and $\ell_{sl}$, each with its defining equation and explicit value, plus the inputs $b_{min}$, $\delta_g$, $\xi_g$, $\epsilon_{leak}$. All entries are $=0$; no law, bound or mesh rule is changed.

$$
(R_1,\dots,R_{25})=0
$$

*Uses:* S1, S3, S4, S8, S10, S12. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 25 ; chars 1390 ; undeclared [] ; reserved [] ; exponent-notation floats: False ; entries 10-25 at stated values: all 0 except 16: 9.0e-13 m and 18: -7.9e-08 (rounding of the 6-digit values)

## Result

$$
\begin{aligned}&(A)\ f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ w=\delta_w+(1-\delta_w)S_m(\psi_s),\ T_{out}=T,\ \rho_{out}=\rho_v;\\&\psi_s=\tfrac12\big(2\min(\max(p_w,0),\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(\min(p_w,1),\tfrac12)\big)^{1/m},\ p_w=\tfrac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\tfrac{f_i}{f_i+f_g},\ T=T_{out},\ \rho_v=\rho_{out};\\&(B)\ c_g=\Big(\int_0^1p^2(1-p)^2dp\Big)^{-1}=30,\ \tfrac{b_{min}}2-\ell_{st}\,\mathrm{arccosh}\big(\tfrac12e^{b_{min}/2\ell_{st}}\big)=\delta_g\Rightarrow\ell_{st}=1.59784\,\mu\mathrm m,\ \tfrac{b_{min}2^{m_l-1}e^{-b_{min}/2\xi_g}}{\xi_gm_lB_{m_l}}=\epsilon_{leak},\ \ell_{sl}=m_l\xi_g=2.50819\,\mu\mathrm m\end{aligned}
$$

Graded SymPy form:

```
(f_i(x, y, z, t) - (delta_w + (1 - delta_w)*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2))*phi(x, y, z, t), f_g(x, y, z, t) - (delta_w + (1 - delta_w)*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2))*(1 - phi(x, y, z, t)), f_r(x, y, z, t) - (1 - (delta_w + (1 - delta_w)*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2))), T_out(x, y, z, t) - T(x, y, z, t), rho_out(x, y, z, t) - rho_v(x, y, z, t), psi_s(x, y, z, t) - ((2*Min(Max(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 0), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(Min(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 1), 1/2))**(1/m_sh)/2), phi(x, y, z, t) - f_i(x, y, z, t)/(f_i(x, y, z, t) + f_g(x, y, z, t)), T(x, y, z, t) - T_out(x, y, z, t), rho_v(x, y, z, t) - rho_out(x, y, z, t), m_sh - ell_s/xi_g, ell_s - (2*delta_g/kappa_gmax)**(1/2), kappa_gmax - 400000, delta_w - 1/10**6, c_g*(1/3 - 2/4 + 1/5) - 1, c_g - 30, b_min/2 - ell_st*log(exp(b_min/(2*ell_st))/2 + sqrt(exp(b_min/ell_st)/4 - 1)) - delta_g, ell_st - 0.00000159784, b_min*2**(m_l - 1)*exp(-b_min/(2*xi_g))/(xi_g*m_l*B_ml) - eps_leak, B_ml - 0.6222207, ell_sl - m_l*xi_g, ell_sl - 0.00000250819, b_min - 5/10**6, delta_g - 75/10**9, xi_g - 15/10**8, eps_leak - 1/100)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Float saturation of $S_m$ near $\psi_s=1$ (and near 0) | Not neglected in the maps, which are exact; this is a floating-point limit. For $m=4.08$, $\psi_s$ round-trips to $10^{-10}$ only for $3.5\times10^{-4}\lesssim\psi_s\lesssim0.9955$. Deep in a pore ($\psi_s\to1$), the back map returns $\psi_s$ with an absolute error up to about $10^{-4}$ ($S_m=1$ in double precision for $1-\psi_s<7\times10^{-5}$). The test range [0.6, 0.9] is inside, with an error of $5\times10^{-15}$. |
| Discrete over- and undershoot of $\psi_s$ outside [0,1] | Quadratic splines can overshoot a 0/1 mask by a few percent of the jump. Outside [0,1] the clamp in $S_m$ makes the forward map constant, so the back map returns 0 or 1 there; $\phi$, $T$ and $\rho_v$ are not affected. |
| Truncation of the sech integral in the leak law (S11) | This is the S049 law itself, kept. Against direct quadrature it understates the leak by 0.24% at $b=2.34\,\mu$m and by $4\times10^{-7}$ at $b=b_{min}$, so $\ell_{sl}$ changes by much less than its stated 6 digits. |
| Rounding of the stated $\ell_{st}$ and $\ell_{sl}$ to 6 digits | The relative differences are $2.8\times10^{-6}$ and $7.5\times10^{-7}$; entry residuals are $9\times10^{-13}$ m and $8\times10^{-8}$ (relative to $\epsilon_{leak}=0.01$). |
| Round trip at larger exponents | Not used, since $m=4.08$. At the bound $m=m_l=16.7$, the $\psi_s$ round-trip error rises to $1.1\times10^{-8}$ on [0.6, 0.9], so a $10^{-10}$ test would fail there. |

## Questions

- {'to': 'foreman', 'text': "I have not seen S093-S095, so I cannot say which suspect caused their relative error of 1.0. An error of exactly 1.0 means a back map returned 0, not a C/K offset (that would give about 1.37). The likely causes are an unresolved intermediate name (S_sh, w_wt, p_w) evaluated as 0, or the unclamped power of a negative p_w. This contract writes every map in full in the fields and outputs, clamps p_w, and passes the 1e-10 test (worst 5e-15). Please make sure the grader's names for the outputs match f_i, f_g, f_r, T_out, rho_out."}
- {'to': 'foreman', 'text': 'T_out is in kelvin, the same as the field T. If the tests or movies expect degrees Celsius, the harness must convert (T_C = T_out - 273.15) outside the contract; otherwise rho_vs(temp0) and the round trip mix units. Please confirm that temp0 is in K.'}

