# 20261124-110337_S019_derive

Run `20261124-121250_20261124-110337_S019_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Settle the contract fraction map for chosen candidate C before model.json is written again. Two model attempts (S017, S018) failed at the script check 'fractions in [0, 1]; every field has a test_range'. Every other check passed, including the round trip and ice + gas = psi. Suspected quantity: the ice volume fraction as a function of phi and psi (S013 step 1). It may leave [0, 1] for phi values inside the range the phi field can take, either in the S015 phi equation or at the solver's phase bounds (the model may read phase_lo and phase_hi from the solver). Show in small graded steps: (1) the range of phi that the S015 equation admits, and its relation to the solver's phase_lo and phase_hi; (2) whether the S013 ice and gas fractions stay in [0, 1] for every psi in [0, 1] and every phi in that range, checked by script at the range ends and at interior samples; (3) if they do not, a fraction map that does stay in that interval, keeps ice + gas = psi, and keeps the contract round trip invertible. Also show the updated consequences for the S013/S014 water equation and the S016 energy equation, so that water and energy stay exactly conserved, with every change stated; (4) a test_range for phi, T (degrees C) and rho_v (kg m^-3) consistent with the result, using only values from parameters.json or the solver. Invent no values. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t) (S013 to S016) | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x,y,z), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature T(x,y,z,t), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $f_{ice}$ | contract ice volume fraction f_ice(x,y,z,t) | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction f_gas(x,y,z,t) | 1 | 0.5 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{v0}$ | vapor diffusivity at 273.15 K (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $C_i$ | volumetric heat capacity of ice (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of grain (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | thermal conductivity of grain (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity psi phi C_i + psi(1-phi) C_a + (1-psi) C_g (S016) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction conductivity psi phi k_i + psi(1-phi) k_a + (1-psi) k_g (S016) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015 S11) | 1 | 4.58e+09 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over ice, ASHRAE form of parameters.json, T in degrees C | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\epsilon$ | interface width read from the solver | $\mathrm{m}$ | 8.58e-07 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (parameters.json theta = 90 deg) | 1 | 0 | introduced |
| $a_1$ | thin-interface constant (parameters.json a1) | 1 | 5 | introduced |
| $d_0$ | capillary length (parameters.json d0) | $\mathrm{m}$ | 1.01e-09 | introduced |
| $N(\phi)$ | local (non-storage, non-flux) part of the S015 phi equation moved to the right side: tau_phi d_t phi = div(psi eps^2 grad phi) + N | 1 | 0.01 | introduced |
| $\Lambda$ | local coupling strength lambda_phi (rho_v - rho_vs(T))/rho_i | 1 | 0.4 | introduced |
| $\sigma$ | supersaturation (rho_v - rho_vs(T))/rho_vs(T_0) | 1 | 0.0001 | introduced |
| $m_0(\phi)$ | N divided by phi (polynomial) | 1 | 1 | introduced |
| $M$ | bound of \|m_0\| and \|m_1\| over the bounded solution | 1 | 10 | introduced |
| $\phi_-$ | negative part min(phi, 0) | 1 | 0 | introduced |
| $(\phi-1)_+$ | positive part max(phi - 1, 0) | 1 | 0 | introduced |
| $\phi^*$ | unstable root of N below 0 (undershoot threshold) | 1 | -0.24 | introduced |
| $\phi_{lo}$ | solver lower phase bound phase_lo (value not in the inputs) | 1 | 0 | introduced |
| $\phi_{hi}$ | solver upper phase bound phase_hi (value not in the inputs) | 1 | 1 | introduced |
| $p(\phi)$ | generic map from phi to the ice share of the pore space, f_ice = psi p | 1 | 0.5 | introduced |
| $p_c(\phi)$ | clamp map (\|phi\| - \|phi - 1\| + 1)/2 = min(max(phi,0),1) | 1 | 0.5 | introduced |
| $\delta$ | small positive distance outside [0,1] | 1 | 0.001 | introduced |
| $W_r$ | regularized stored water density (S014) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $H$ | enthalpy density (S016) | $\mathrm{J\,m^{-3}}$ | -1.3e+09 | introduced |
| $\Omega$ | computational domain | $\mathrm{m^{3}}$ | 1e-12 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order). Candidate C with the S013 fractions, the S014 water equation, the S015 $\phi$ equation (with the regularized storage $\tau_\phi\partial_t\phi$) and the S016 energy equation, all as given in inputs/.
- **A2.** A2: The initial $\phi$ lies in $[0,1]$ everywhere, the grain included (S015 A4 sets 0 there), and the outer boundaries are no-flux or periodic for $\phi$.
- **A3.** A3: The fields are smooth and bounded on the time interval considered, so that $\|m_0\|,\|m_1\|\le M$ (local Lipschitz bound used in Gronwall's inequality).

## Derivation

### S1. The local terms of the phi equation vanish at 0 and 1

Move everything except the storage $\tau_\phi\partial_t\phi$ (S015 S6) and the flux to the right side, and call the local part $N$. With $\Lambda=\lambda_\phi(\rho_v-\rho_{vs}(T))/\rho_i$, every term of $N$ carries the factor $\phi(1-\phi)$, so $N=\phi\,m_0(\phi)=(1-\phi)\,m_1(\phi)$ with polynomials $m_0$, $m_1$. The constants $\phi\equiv0$ and $\phi\equiv1$ are therefore exact solutions for any $\rho_v$, $T$ and $\psi$.

$$
\tau_\phi\partial_t\phi=\nabla\cdot(\psi\epsilon^2\nabla\phi)+N,\quad N=-\psi\phi(1-\phi)(1-2\phi)+\psi\Lambda\phi^2(1-\phi)^2+\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\quad N(0)=N(1)=0
$$

*Uses:* given. *Operation:* factor the S015 residual at phi = 0 and phi = 1. *Checked by:* `check_s1` in `scratch/check.py`: S1: N(0) = 0 ; N(1) = 0 ; N/phi polynomial: True ; N/(1-phi) polynomial: True

### S2. The S015 equation keeps phi in [0, 1]

Multiply by $\phi_-=\min(\phi,0)$ and integrate over $\Omega$. The flux term gives $-\int\psi\epsilon^2|\nabla\phi_-|^2\le0$, because its boundary term vanishes for no-flux or periodic boundaries, and $N\phi_-=m_0\phi_-^2\le M\phi_-^2$. Gronwall then gives $\int\phi_-^2=0$ for all $t$ if it is 0 at $t=0$. The same argument with $(\phi-1)_+$ and $m_1$ gives $\phi\le1$. So the range the continuous S015 equation admits is exactly $[0,1]$. The storage weight $\tau_\phi>0$ everywhere (S015 S6) holds in the grain too. A 1D explicit run with $|\Lambda|$ up to 4.7 and initial values exactly 0 and 1 stays in $[0,1]$.

$$
\frac{d}{dt}\int_\Omega\frac{\tau_\phi}{2}\phi_-^2\,dV=-\int_\Omega\psi\epsilon^2|\nabla\phi_-|^2dV+\int_\Omega m_0\phi_-^2dV\le M\int_\Omega\phi_-^2dV\ \Rightarrow\ 0\le\phi\le1
$$

*Uses:* S1, A2, A3. *Operation:* multiply by phi_- (and (phi-1)_+), integrate over Omega, Gronwall. *Checked by:* `check_s2` in `scratch/check.py`: S2: N*phi - m0*phi^2 = 0 ; m0 = (phi - 1)*(Lambda*phi**2*psi - Lambda*phi*psi - cos_theta*eps*gradpsi - 2*phi*psi + psi); 1D explicit run, |Lambda| up to 4.68: min phi over run = 0.000e+00, max = 1.000000

### S3. Discrete undershoots and the solver's phase bounds

A finite-element solution has no maximum principle, so it can leave $[0,1]$ slightly. Below 0, $N\approx-\psi\phi>0$ restores $\phi$, but $N$ has a second root $\phi^*$ below 0 when $\Lambda<0$, beyond which an undershoot grows. For $\sigma=-d_0/\epsilon$ (the largest curvature the interface resolves), $\Lambda=-a_1$ and $\phi^*=-0.2385$. So the solver's phase_lo and phase_hi, whose values are not in my inputs, are numerical bounds on the discrete solution and not part of the model's range. Consistency requires $\phi_{lo}\le0$ and $\phi_{hi}\ge1$, so that they do not cut $[0,1]$. Unless they equal 0 and 1, they are not a valid test_range for the contract fractions (S4).

$$
-(1-2\phi)+\Lambda\phi(1-\phi)=0\Rightarrow\phi^*=\frac{\Lambda+2+\sqrt{\Lambda^2+4}}{2\Lambda}\ \xrightarrow{\Lambda=-a_1}\ -0.2385;\qquad [0,1]\subseteq[\phi_{lo},\phi_{hi}]
$$

*Uses:* S1, S2. *Operation:* solve N = 0 for the roots other than 0 and 1; substitute Lambda = -a_1. *Checked by:* `check_s3` in `scratch/check.py`: S3: interior roots: [(Lambda - sqrt(Lambda**2 + 4) + 2)/(2*Lambda), (Lambda + sqrt(Lambda**2 + 4) + 2)/(2*Lambda)]; with Lambda = -a1: ['0.8385', '-0.2385']; N(psi=1, Lambda=-a1) near 0: -phi

### S4. S013 fractions are in [0, 1] exactly when phi is in [0, 1]

Test $f_{ice}=\psi\phi$ and $f_{gas}=\psi(1-\phi)$ (S013 S1) at every $\psi\in[0,1]$. At $\psi=1$, $f_{ice}\ge0$ needs $\phi\ge0$ and $f_{gas}\ge0$ needs $\phi\le1$. For $\phi\in[0,1]$, both are products of numbers in $[0,1]$. The script checks the range ends 0 and 1, interior samples 0.25, 0.5, 0.75, and points outside: $-0.1$, $-10^{-3}$, $1+10^{-3}$ (printed as '+1' by the 3-digit format) and $1.1$. Only the points outside fail. The sum and the round trip are unchanged.

$$
\{0\le\psi\phi\le1,\ 0\le\psi(1-\phi)\le1\ \forall\psi\in[0,1]\}\iff\phi\in[0,1];\qquad f_{ice}+f_{gas}=\psi,\quad \frac{f_{ice}}{f_{ice}+f_{gas}}=\phi
$$

*Uses:* S2, given. *Operation:* evaluate the fractions on a grid of psi in [0,1] at the phi range ends, interior samples and outside points. *Checked by:* `check_s4` in `scratch/check.py`: S4: phi = -0.1: False (min f_ice -0.1); -0.001: False (min f_ice -0.001); 0, 0.25, 0.5, 0.75, 1: True; 1+1e-3: False (min f_gas -0.001); 1.1: False (min f_gas -0.1); f_ice+f_gas-psi = 0 ; round trip = phi

### S5. Diagnosis of the S017/S018 failure

By S2 and S4, the S013 map stays in $[0,1]$ over the whole range the S015 equation admits. It leaves $[0,1]$ only if the test samples $\phi$ outside $[0,1]$, for example over $[\phi_{lo},\phi_{hi}]$ with $\phi_{lo}<0$ or $\phi_{hi}>1$. The worst values are then $\psi\phi_{lo}$ and $\psi(1-\phi_{hi})$. I do not have the S017/S018 model files, so this is the only cause consistent with the inputs, not a confirmed one (question).

$$
\min f_{ice}=\min(0,\phi_{lo}),\quad \min f_{gas}=\min(0,1-\phi_{hi})\quad(\psi=1)
$$

*Uses:* S3, S4. *Operation:* evaluate the fractions at the solver bounds. *Checked by:* `check_s4` in `scratch/check.py`: same grid as S4: failure only for phi outside [0,1]

### S6. No smooth bounded map can equal phi on [0, 1]

Suppose a new map $f_{ice}=\psi p(\phi)$ must stay in $[0,1]$ on a range wider than $[0,1]$. Suppose it also keeps $p=\phi$ on $[0,1]$, which is needed so that S013 to S016 and the calibrated $a_1$, $a_2$ (S015 S10) are unchanged where the physics lives. If $p$ is $C^1$, then $p(0)=0$ and $p'(0)=1$ give $p(-\delta)<0$ for small $\delta$. The same holds at 1. So any bounded map must either have a kink at 0 and 1, or differ from $\phi$ inside $[0,1]$. Differing inside $[0,1]$ changes the latent and water source $\psi\rho_ip'(\phi)\partial_t\phi$, and the thin-interface constants would have to be derived again.

$$
p\in C^1,\ p|_{[0,1]}=\phi\ \Rightarrow\ p(-\delta)=-\delta+o(\delta)<0,\quad p(1+\delta)=1+\delta+o(\delta)>1
$$

*Uses:* S4, S5. *Operation:* first-order Taylor expansion of p at 0 and at 1. *Checked by:* `check_s6` in `scratch/check.py`: S6: p(-delta) = ... -> -delta < 0 ; at 1: p(1+delta) = 1 + delta + o(delta) > 1

### S7. The bounded alternative: the clamp, and its cost

The only map that equals $\phi$ on $[0,1]$ and stays in $[0,1]$ elsewhere is the clamp $p_c$. It can be written with the allowed operators. Its derivative jumps from 0 to 1 at $\phi=0$ and $\phi=1$, and the generated value there depends on the code generator: SymPy's lambdify gives 0.5, while $\phi/\sqrt{\phi^2}$ in C gives NaN. Bulk gas initialized at exactly $\phi=0$ would sit on the kink, so the Jacobian check could fail there. The contract round trip stays invertible from contract to fields to contract, because $\phi=f_{ice}/\psi\in[0,1]$. From fields to contract to fields it is not invertible outside $[0,1]$.

$$
p_c(\phi)=\tfrac12\big(\sqrt{\phi^2}-\sqrt{(\phi-1)^2}+1\big)=\min(\max(\phi,0),1),\quad p_c'(\phi)=\begin{cases}0&\phi<0\ \text{or}\ \phi>1\\1&0<\phi<1\end{cases}
$$

*Uses:* S6. *Operation:* write min(max(phi,0),1) with absolute values; differentiate. *Checked by:* `check_s7` in `scratch/check.py`: S7: clamp samples: [(-0.3, 0.0), (-0.001, 0.0), (0, 0.0), (0.4, 0.4), (1, 1.0), (1.002, 1.0), (1.5, 1.0)]; dp_c/dphi as generated code at phi = 0, 0.5, 1: [0.5, 1.0, 0.5]

### S8. Water equation for a general map p

If $f_{ice}=\psi p(\phi)$, water stays exactly conserved only if the S014 storage and flux use the same $p$. Here $W_r=\psi\rho_ip+\rho_v$, the flux is $\psi(1-p)D_v\nabla\rho_v$, and the exchange rate is $\dot m=\psi\rho_ip'(\phi)\partial_t\phi$. It is still a time derivative minus a divergence, so $\int W_r$ is constant. With $p=\phi$ it is exactly the S014 residual: no change.

$$
R_w^{(p)}=\partial_t\big(\psi\rho_ip(\phi)+\rho_v\big)-\nabla\cdot\big[\psi(1-p(\phi))D_v(T)\nabla\rho_v\big],\qquad R_w^{(\phi)}=R_{r}^{S014}
$$

*Uses:* S4, A1. *Operation:* replace phi by p(phi) in the S014 stored water and flux; product rule. *Checked by:* `check_s8` in `scratch/check.py`: S8: d_t W_r - expanded = 0; R(p = identity) - R_S014 = 0; int_0^{2pi} d_X F1 dX = 0; units kg m^-3 s^-1 for all three terms

### S9. Energy equation for a general map p

Likewise, the S016 enthalpy is rebuilt with $p$: $C$, $k$ and the latent part $-L\rho_i\psi p$. It stays $\partial_tH-\nabla\cdot(k\nabla T)$, so energy is exactly conserved. Adding $L$ times the water residual of S8 still cancels the latent term, so water and energy use the same $\dot m$. With $p=\phi$ it is exactly the S016 residual: no change.

$$
R_E^{(p)}=\partial_t\big[C_p(T+T_{abs0}-T_0)-L\rho_i\psi p\big]-\nabla\cdot(k_p\nabla T),\ C_p=\psi pC_i+\psi(1-p)C_a+(1-\psi)C_g,\ k_p=\psi pk_i+\psi(1-p)k_a+(1-\psi)k_g,\quad R_E^{(\phi)}=R_E^{S016}
$$

*Uses:* S8, A1. *Operation:* replace phi by p(phi) in the S016 enthalpy, capacity and conductivity; product rule. *Checked by:* `check_s9` in `scratch/check.py`: S9: d_t H - div(k grad T) - expanded = 0; R(p = identity) - R_S016 = 0; coefficient of L*rho_i*psi*d_t p in R_E + L R_r: True (zero)

### S10. Decision: keep the S013 map; S014 and S016 unchanged

By S2 the model's $\phi$ lives in $[0,1]$, and on it the S013 map is valid (S4). The only bounded alternative, the clamp (S7), adds kinks into the Jacobian at the bulk-gas and bulk-ice values. So the fix is in the test_range, not in the map, with $p=\phi$. The water (S8) and energy (S9) residuals are then those of S014 and S016 without change. The result tuple holds the map and both residuals. If the foreman requires the contract to cover $[\phi_{lo},\phi_{hi}]\supsetneq[0,1]$, the clamp with S8 and S9 at $p=p_c$ is the alternative (question).

$$
f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\quad R_w=\psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot[\psi(1-\phi)D_v\nabla\rho_v],\quad R_E=C\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot(k\nabla T)
$$

*Uses:* S2, S4, S7, S8, S9. *Operation:* select p = phi; substitute into S8 and S9. *Checked by:* `check_s8` in `scratch/check.py`: R(p = identity) - R_S014 = 0 (check_s8); R(p = identity) - R_S016 = 0 (check_s9)

### S11. Test ranges

$\phi\in[0,1]$, the invariant set of S2 (integers only). For $T$, the lower end is the run temperature $T_0-T_{abs0}=-20\,^\circ$C (parameters.json T0, temp_C), and the upper end is $0\,^\circ$C ($T_{abs0}-T_{abs0}$), where ice would melt, which the brief excludes. $D_v$ and $\rho_{vs}$ are finite on this range ($p_{vs}=611$ Pa $<p_{atm}$). For $\rho_v$, the range is $[0,\rho_{vs}(0\,^\circ\mathrm{C})]$, computed with the parameters.json ASHRAE law: $5.047\times10^{-3}$ kg m$^{-3}$. This covers saturation at every $T$ in range and the supersaturations around $-20\,^\circ$C. At the corners of the $(\psi,\phi)$ range, $C$, $k>0$ and all fractions are in $[0,1]$.

$$
\phi\in[0,1],\quad T\in[T_0-T_{abs0},\,0]=[-20,0]\,^\circ\mathrm{C},\quad \rho_v\in[0,\rho_{vs}(0\,^\circ\mathrm{C})]=[0,\,5.047\times10^{-3}]\ \mathrm{kg\,m^{-3}}
$$

*Uses:* S2, S4, given. *Operation:* evaluate the parameter laws at the range ends. *Checked by:* `check_s11` in `scratch/check.py`: S11: T range [-20.00, 0.00] C; rho_vs(T_lo) = 8.486853e-04 (parameters.json 8.486853e-04), rho_vs(0 C) = 5.047249e-03 kg/m^3, p_vs(0 C) = 611.40 Pa < p_atm; D_v at ends = 1.897954e-05, 2.178000e-05; corners: C >= 1400, k >= 0.02, fractions in [0,1]

## Result

$$
\Big(f_{ice}-\psi\phi,\ f_{gas}-\psi(1-\phi),\ \psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot[\psi(1-\phi)D_v(T)\nabla\rho_v],\ C(\psi,\phi)\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot[k(\psi,\phi)\nabla T]\Big)=0,\quad \phi\in[0,1],\ T\in[T_0-T_{abs0},\,0]\,^\circ\mathrm{C},\ \rho_v\in[0,\rho_{vs}(0\,^\circ\mathrm{C})]
$$

Graded SymPy form:

```
(f_ice(x, y, z, t) - psi(x, y, z)*phi(x, y, z, t), f_gas(x, y, z, t) - psi(x, y, z)*(1 - phi(x, y, z, t)), psi(x, y, z)*rho_i*Derivative(phi(x, y, z, t), t) + Derivative(rho_v(x, y, z, t), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z), (psi(x, y, z)*phi(x, y, z, t)*C_i + psi(x, y, z)*(1 - phi(x, y, z, t))*C_a + (1 - psi(x, y, z))*C_g)*Derivative(T(x, y, z, t), t) + psi(x, y, z)*(C_i - C_a)*(T(x, y, z, t) + T_abs0 - T0)*Derivative(phi(x, y, z, t), t) - L_sub*rho_i*psi(x, y, z)*Derivative(phi(x, y, z, t), t) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), x), x) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), y), y) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), z), z))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discrete undershoots of $\phi$ outside $[0,1]$ from the finite-element solution | Not part of the continuous model. Restored by $N\approx-\psi\phi$ as long as $\phi>\phi^*$, with $\phi^*\approx-0.24$ for $\sigma=-d_0/\epsilon$. Their effect on the contract fractions is of the size of the undershoot itself. S016 notes that $C\le0$ below $\phi=-7.8\times10^{-4}$. |
| Possible other causes of the S017/S018 failure (a test_range for $\psi$, $T$ or $\rho_v$) | The fractions do not depend on $T$ or $\rho_v$. A missing test_range is a separate part of the same check. The S017/S018 model files are not in the inputs, so this cannot be checked here. |

## Questions

- {'text': "What values do the solver's phase_lo and phase_hi have, and does the solver clip $\\phi$ to them? They are not in my inputs. The result needs $\\phi_{lo}\\le0\\le1\\le\\phi_{hi}$, and the contract test_range for $\\phi$ should be $[0,1]$, not $[\\phi_{lo},\\phi_{hi}]$, unless they equal 0 and 1.", 'to': 'foreman'}
- {'text': 'Can you confirm from the S017/S018 model files that their $\\phi$ test_range extended beyond $[0,1]$ (for example to phase_lo/phase_hi)? S5 identifies this as the only cause consistent with my inputs, but I could not see those files.', 'to': 'foreman'}
- {'text': 'If the contract must give fractions in $[0,1]$ also for discrete values outside $[0,1]$, the only map that leaves the model unchanged on $[0,1]$ is the clamp $p_c$ (S7), used in water and energy as in S8 and S9. Its kinks at $\\phi=0$ and $\\phi=1$ may break the Jacobian check. I recommend keeping $p=\\phi$ with test_range $[0,1]$ (S10). Do you agree?', 'to': 'foreman'}
- {'text': 'T test_range: parameters.json gives only $-20\\,^\\circ$C (T0, temp_C) and $0\\,^\\circ$C ($T_{abs0}$). I used $[-20,0]\\,^\\circ$C. Cases with a gradient of a few K around $-20\\,^\\circ$C go below $-20$, but a lower value would have to be invented. Is $[-20,0]$ acceptable, or should the user give a lower bound?', 'to': 'foreman'}
- {'text': "The $\\rho_v$ upper bound $5.047\\times10^{-3}$ kg m$^{-3}$ is $\\rho_{vs}(0\\,^\\circ\\mathrm{C})$, computed from the parameters.json ASHRAE law rather than tabulated. Does a value computed this way count as 'from parameters.json', or should the model compute it from the parameters (rho_vs(T) at T = 0)?", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

