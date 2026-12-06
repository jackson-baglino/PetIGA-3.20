# A phase-field model of ice, water vapor and heat in the pores of a granular regolith (methods, draft 2)

We model the deposition and sublimation of water ice in the pores of a packing of rigid basalt grains filled with air at 1 atm, between $-80$ and $0\,^\circ$C. The unknowns are the ice phase field $\phi$ in the pore space (1 in ice, 0 in gas), the vapor density $\rho_v$ in the gas, the temperature $T$, and a smoothed grain field $\psi_s$. The grains enter by the smoothed-boundary (diffuse-domain) method: a gridded pore mask (1 in pore space, 0 in grain) is smoothed by a screened Poisson equation and sharpened into a wall indicator $S$, which decays into a grain over the wall width $\xi_g$. $S$ weights the gradient, double-well and coupling terms of the $\phi$ equation and the water flux, so phase-field and water fluxes through a grain are small, while heat is conducted and stored in the grains. The coupling constant $\lambda_c$ and the relaxation time $\tau_\phi$ come from a thin-interface analysis of the grain-free equations, which sets them so that the model reproduces the Gibbs-Thomson condition with attachment kinetics, $\rho_v=\rho_{vs}(T)(1+d_0\chi)+\rho_i\beta_{sub}v_n$, with $\rho_{vs}$ and $d_0$ at the local temperature. Water (ice plus vapor) and energy are written as divergence laws, so the continuous equations conserve both. We solve the equations with PetIGA on quadratic B-splines with implicit generalized-$\alpha$ time stepping, using C code for the residual and its analytic Jacobian generated from one model file. Three features of the equations are meant to prevent a spurious gas layer where ice meets a grain. First, the volume fractions are $\phi_i=S\phi$, $\phi_a=S(1-\phi)$ and $\phi_s=1-S$: one field divides the pore space between ice and gas, so air is never the remainder $1-\phi_i-\phi_s$ of two independently evolving fields, as it was in the project's earlier three-phase formulation, and $\phi_a\ge0$ wherever $0\le\phi\le1$, which the continuous $\phi$ equation preserves. Second, the grain is not a phase with interfaces of its own; the ice meets it through a wetting term that imposes Young's contact angle. Third, no penalty or exchange term acts on $\phi$ where $\phi=1$. These properties hold only under conditions: $\phi\equiv1$ is a steady state only if $\phi=1$ inside the grain as well, whereas grains start at $\phi=0$; and a flat gas film between ice and a flat grain wall is shown to be nonstationary only at saturation, with the exact wall gradient, without the growth limiter, and for a contact angle strictly between $0^\circ$ and $180^\circ$. None of these properties has passed a test yet. In a closed-box test with a grain, $\phi$ left $[0,1]$ next to the grain wall, down to $-0.040$ at grain nodes and up to $1.012$ at pore nodes, so the unclamped air fraction $S(1-\phi)$ was negative there, no lower than $-0.012$. The water test, which counts water through the clamped output fractions, failed. The model's own stored water changed by 0.11 % of the water that changed phase, but its stored energy drifted by 3.5 % of the latent heat of that water and was still rising after the exchange had stopped. The ice-grain contact angle and the absence of a gas film have no test.

*Reading note (to be removed from the journal text).* Bracketed tags give the source of each statement. [M: name] is an entry of the model file `scripts/model_development/codegen/models/run3/run3_S107.json` in the worktree `.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/`, and [M note k] is item $k$ of its description. "S041.S11" is sub-step S11 of derivation step S041 in `runs/model-development/full-run/20261125-201254/steps/`; [Deriv.] is `run3_S107_derivation.md` next to the model file. [R: id] is a test record under `~/SimulationResults/review_scratch/2026-11-29_run3_*/`; [Cons.] is `studies/run3_tests/results/R3W_conservation_2026-11-29.json`. Tags marked "carried over" come from the previous draft (`methods_draft.md`) and were not reopened for this version. Where the model file and a derivation step differ, the model file is the statement of the model. The sources for the earlier spurious air are `docs/planning/18_f2_implementation_plan.md` (line 33), `docs/model_description.md` (section 13) and `docs/run3/comparison_with_current_model.md` (section 10).

## 2. Phase-field model for ice, vapor and heat in regolith pores

The phase-field method represents each phase by a field that varies smoothly across a thin interface, so a moving-boundary problem is solved on a fixed mesh. We use it for a pore space bounded by fixed grains and shared by ice and humid air. The ice grows by deposition and shrinks by sublimation; the vapor diffuses through the air; latent heat is released or absorbed at the ice surface and conducted through ice, air and grains. There is no liquid water. The grains do not move, are impermeable to vapor, and conduct and store heat. They enter the equations by the smoothed-boundary (diffuse-domain) method, in which a smooth indicator of the pore space weights the equations on a mesh that does not conform to the grains (Li et al. 2009; Yu, Chen and Thornton 2012; the derivation treats the two as one method).

We make the following assumptions [S038, assumptions and neglected effects; carried over]. The pore air is at rest and at uniform pressure $p_a=101325$ Pa, and vapor moves by molecular diffusion only; Stefan flow is left out, at most 0.6 % at $0\,^\circ$C. Vapor and air are ideal gases. Energy is measured from ice at the run temperature $T_0$. Latent heat, specific heats and conductivities are constant, and the heat capacity of the vapor is left out. Temperature is continuous across every interface. The ice-vapor surface energy and the attachment kinetics are isotropic.

### 2.1. Model variables

The model has four unknowns, defined at every point of the domain $\Omega$ [M: fields]:

- $\phi(\mathbf x,t)$, the ice phase field in the pore space: 1 in ice, 0 in gas. It starts at 0 inside grains, where it has no physical meaning, and is not held there.
- $\rho_v(\mathbf x,t)$, the vapor mass density per unit gas volume (kg m$^{-3}$).
- $T(\mathbf x,t)$, the temperature in kelvin, continuous through ice, gas and grains (`T_K` in the model file).
- $\psi_s(\mathbf x)$, the smoothed pore indicator. It has no time derivative; it is computed from the gridded pore mask $P_m$ (1 in pore space, 0 in grain) by the elliptic equation of Section 2.2.4.

From $\psi_s$ we build the sharpened wall indicator $S=S_m(\psi_s)$ (Section 2.3): $S=1$ in the pore space and $S\to0$ in a grain, with a transition of width $\xi_g$ at the grain surface. Following Moure and Fu (2024), we describe the mixture by the volume fractions of ice, air and grain:
$$
\phi_i=S\,\phi,\qquad \phi_a=S\,(1-\phi),\qquad \phi_s=1-S,\qquad \phi_i+\phi_a+\phi_s=1. \tag{1}
$$
The sum holds identically. The grain fraction is fixed by the geometry, and $\phi$ only divides the pore fraction $S$ between ice and air. The output of the model is the ice fraction $S\phi_c$, the gas fraction $S(1-\phi_c)$, the temperature $T-273.15$ K in degrees Celsius and $\rho_v$, with $\phi_c=\min(\max(\phi,0),1)$ [M: to_contract, f_ice, f_gas].

### 2.2. Model equations

We now introduce the four equations that govern $\phi$, $T$, $\rho_v$ and $\psi_s$. The model file writes each in the form $F_0-\nabla\cdot\mathbf F_1=0$ [M: equations]. Below we write each in strong form, with the time derivative on the left. The only changes from the model file are the moving of terms between sides and the identities stated with each equation.

#### 2.2.1. Phase evolution equation

The ice phase field obeys [M: equations.phi]
$$
w\,\tau_\phi\,\frac{\partial\phi}{\partial t}=\nabla\cdot\big(S\,W^2\nabla\phi\big)-S\,f'(\phi)+\lambda_c\,S\,g'(\phi)\,U+\sqrt2\,W\cos\theta\;\phi(1-\phi)\,|\nabla S|_n-w\,\tau_\phi\,G_{lim}. \tag{2}
$$
The first two terms on the right are Allen-Cahn kinetics. $W$ is the width of the diffuse ice-gas interface, a numerical length (Section 3). $f'(\phi)=2\phi(1-\phi)(1-2\phi)$ is the derivative of the double well $f=\phi^2(1-\phi)^2$, which makes $\phi=0$ and $\phi=1$ the two stable states [M: f_dw]. The relaxation time $\tau_\phi$ (s) is the inverse of a mobility; it sets how fast $\phi$ responds to its driving force. The storage weight $w=\delta_w+(1-\delta_w)S$ equals $S$ except for a floor $\delta_w=10^{-6}$ that keeps the time derivative from vanishing inside grains (Eq. 9). In a grain-free pore ($S=w=1$) the one-dimensional equilibrium profile is $\phi_0=\tfrac12\big[1-\tanh\big(r/(\sqrt2W)\big)\big]$, with $r$ the signed distance from the $\phi=1/2$ level, positive into the gas [S041.S3].

The third term couples $\phi$ to the vapor. $U=\rho_v/\rho_{vs}(T)-1$ is the supersaturation, with $\rho_{vs}$ the saturation vapor density over flat ice at the local temperature [M: U_s]. The tilting function $g'(\phi)=c_g\,\phi^2(1-\phi)^2$ with $c_g=30$ confines the coupling to the interface; $c_g=30$ makes $g$ rise by exactly 1 from gas to ice, since $\int_0^1p^2(1-p)^2\,dp=1/30$ [M: g_tl]. This term plays the role of the $\alpha_{sub}$ term of Moure and Fu (2024, Eq. 1). Where $S=w=1$, dividing Eq. 2 by $\tau_\phi$ gives the coupling rate $\big(c_g\lambda_c\rho_i/(\tau_\phi\rho_{vs})\big)\,\phi^2(1-\phi)^2\,(\rho_v-\rho_{vs})/\rho_i$; there $\phi_i^2\phi_a^2=\phi^2(1-\phi)^2$, so the factor $c_g\lambda_c\rho_i/(\tau_\phi\rho_{vs})$ corresponds to their $\alpha_{sub}$. In our model $\lambda_c$ and $\tau_\phi$ are fixed by the thin-interface analysis of Section 2.4, at the local temperature.

The fourth term is the wetting term. It sets the contact angle $\theta$ of the ice on the grain (Section 2.5). $|\nabla S|_n=\big(|\nabla S|^2+\delta_a^2/W^2\big)^{1/2}$ is the norm of $\nabla S$ with a floor $\delta_a=10^{-5}$, which keeps it differentiable where $\nabla S=0$ [M: gpsi_n, F_wet]. The model file writes it as $\big(S_m'(\psi_s)^2|\nabla\psi_s|^2+\delta_a^2/W^2\big)^{1/2}$, which is the same quantity because $\nabla S=S_m'(\psi_s)\nabla\psi_s$; the model's `dS_sh` equals $S_m'$ on each branch of Eq. 8 and is 0 outside $[0,1]$. Because of the floor, $|\nabla S|_n=\delta_a/W\ne0$ where $S$ is uniform, inside grains included.

The last term is a growth limiter, which has no counterpart in Moure and Fu (2024). Growth of ice consumes vapor, so growth must stop before $\rho_v$ reaches zero. The limiter is [M: G_lim, rho_fl, eps_rho]
$$
G_{lim}=L_g\,\max(\partial_t\phi,0),\qquad L_g=\max\Big(0,\ \frac{\epsilon_v\,\rho_{vs}}{\max(\rho_v,\rho_{fl})}-1\Big),\qquad \rho_{fl}=\epsilon_\rho\,\rho_{vs},\qquad \epsilon_\rho=\frac{d_0(T_0)}{n_\rho R_{ref}} .
$$
Because $\partial_t\phi+L_g\max(\partial_t\phi,0)=(1+L_g)\,\partial_t\phi$ for $\partial_t\phi>0$ and $=\partial_t\phi$ otherwise, the limiter multiplies the relaxation time of growth by $1+L_g$ and leaves sublimation unchanged. $L_g>0$ only where $\rho_v<\epsilon_v\rho_{vs}$, with $\epsilon_v=10^{-3}$. The floor $\rho_{fl}$ keeps $L_g$ finite at $\rho_v=0$; $\epsilon_\rho$ is 1 % ($n_\rho=100$) of the Gibbs-Thomson shift $d_0/R_{ref}$ of the largest resolved ice radius, $R_{ref}=24\,\mu$m. The limiter is a construction of the derivation with no literature source [S039.S3, S078.S10; carried over].

Without the limiter and with the exact $|\nabla S|$, Eq. 2 is the relaxation of a free energy plus the coupling term. With
$$
\mathcal F[\phi]=H\int_\Omega\Big[S\Big(\frac{W^2}{2}|\nabla\phi|^2+f(\phi)\Big)+|\nabla S|\,f_w(\phi)\Big]\,dV,\qquad f_w(\phi)=-\sqrt2\,W\cos\theta\Big(\frac{\phi^2}{2}-\frac{\phi^3}{3}\Big),\qquad H=\frac{3\sqrt2\,\gamma_{iv}}{W}, \tag{3}
$$
the variational derivative is $H^{-1}\delta\mathcal F/\delta\phi=-\nabla\cdot(SW^2\nabla\phi)+Sf'(\phi)-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla S|$, since $f_w'(\phi)=-\sqrt2W\cos\theta\,\phi(1-\phi)$. Eq. 2 is then $w\tau_\phi\partial_t\phi=-H^{-1}\delta\mathcal F/\delta\phi+\lambda_cSg'(\phi)U$ [S046.S1 to S046.S4, carried over; S047.S1]. $H$ scales $\mathcal F$ so that the energy of a flat ice-gas interface, $\sqrt2W/6$ per unit area in reduced units [S041.S8], equals $\gamma_{iv}$, the ice-vapor surface energy. This is the structure of Moure and Fu's Eqs. 1 and 4, with one phase field in place of three and the grain entering through $S$.

#### 2.2.2. Energy conservation equation

The stored energy per unit volume, measured from ice at $T_0$, is $e=C\,(T-T_0)+L_{sub}\,w\,a_g\,\rho_v$, and it obeys [M: equations.T_K, e_t, de_dt]
$$
\frac{\partial}{\partial t}\Big[C\,(T-T_0)+L_{sub}\,w\,a_g\,\rho_v\Big]=\nabla\cdot\big(k\,\nabla T\big)-L_{sub}\,\nabla\cdot\big(S\,\mathbf J\big). \tag{4}
$$
Here $C$ is the volumetric heat capacity and $k$ the conductivity (Eqs. 10 and 11), $L_{sub}$ the latent heat of sublimation, $a_g$ the gas factor (Eq. 9) and $S\mathbf J$ the water flux of Eq. 5. All water moves as vapor, so the energy flux carries $L_{sub}$ times the water flux. The model file writes the time derivative by the chain rule [M: dC_dt, de_dt]; it is exactly $\partial_te$ when the derivative of the clamp in $a_g$ is taken as 1, which holds for $0\le\phi\le1$ [M note 4].

To compare with Moure and Fu's Eq. 12, subtract $L_{sub}$ times the water equation (Eq. 5). The $a_g$ terms of the model file's expressions cancel identically, and so do the fluxes $L_{sub}S\mathbf J$, which leaves $\partial_t[C(T-T_0)]-L_{sub}\rho_i\partial_t(w\phi)-\nabla\cdot(k\nabla T)=0$ [S078.S3]. With $\partial_tC=w(\rho_ic_i-C_g)\partial_t\phi+(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)\partial_tw$, which follows from Eq. 10, this is
$$
C\,\frac{\partial T}{\partial t}=\nabla\cdot\big(k\,\nabla T\big)+\rho_i\,L_{sub}\,\frac{\partial(w\phi)}{\partial t}-(T-T_0)\,\frac{\partial C}{\partial t}. \tag{4'}
$$
Eq. 4' is a linear combination of the model's energy and water equations, so the system with Eq. 4' in place of Eq. 4 has the same solutions; we show it only for reading. Its first two terms have the form of Moure and Fu's Eq. 12 for sublimation, with $\rho_i$ in place of their mixture density $\rho(\bar\phi)$ in the latent term, and with the latent source written through the ice fraction $w\phi$. The last term keeps total energy exactly conserved when the heat capacities of ice and air differ; it corresponds to the term $(\rho_ic_i-C_g)(T-T_0)v_n$ of the sharp-interface energy balance [S038.S7]. Moure and Fu solve the temperature form of their Eq. 12; we solve the conservative form, Eq. 4.

#### 2.2.3. Mass conservation of water

The water stored per unit volume, ice plus vapor, is $m=w\,(\rho_i\phi+a_g\rho_v)$, and it obeys [M: equations.rho_v, m_t, dm_dt]
$$
\frac{\partial}{\partial t}\Big[w\,(\rho_i\phi+a_g\rho_v)\Big]=-\nabla\cdot\big(S\,\mathbf J\big),\qquad \mathbf J=-\frac{D_v(T)}{T}\,\mathsf M\,\nabla(\rho_vT), \tag{5}
$$
$$
\mathsf M=a_g\,\mathbf I+(1-a_g)\,\frac{\nabla\phi\otimes\nabla\phi}{|\nabla\phi|^2+\delta_a^2/W^2}. \tag{6}
$$
$D_v(T)$ is the vapor diffusivity in air (Eq. 12), and $S\mathbf J$ is the physical water flux, which decays with $S$ inside grains. As for Eq. 4, the model file writes the time derivative by the chain rule with the derivative of the clamp in $a_g$ taken as 1, exact for $0\le\phi\le1$ [M note 4]. The model file writes $\mathbf J$ in components, $J_l=-(D_v/T)\big[a_g\,\partial_l(\rho_vT)+(1-a_g)\,\partial_l\phi\,G_n\big]$ with $G_n=\nabla\phi\cdot\nabla(\rho_vT)/(|\nabla\phi|^2+\delta_a^2/W^2)$ [M: grT_x, G_n, J_x]; this equals $\mathsf M\nabla(\rho_vT)$ term by term [S078.S2].

Subtracting $\rho_i\partial_t(w\phi)$ from both sides of Eq. 5 gives the vapor balance in the form of Moure and Fu's Eq. 14:
$$
\frac{\partial\,(w\,a_g\,\rho_v)}{\partial t}=\nabla\cdot\Big(S\,\frac{D_v}{T}\,\mathsf M\,\nabla(\rho_vT)\Big)-\rho_i\,\frac{\partial(w\phi)}{\partial t}. \tag{5'}
$$
The vapor is stored in the gas fraction $w\,a_g$, and ice growth is a sink of vapor at density $\rho_i$ (their $\rho_{SE}=\rho_i$ for sublimation). For $0\le\phi\le1$, $w\,a_g=w(1-\phi)+\delta_a\,w\phi$, so vapor is also stored in ice at the small weight $\delta_a=10^{-5}$, which keeps the storage term from vanishing in bulk ice [S071.S1, S071.S5; carried over]. Eq. 5 differs from Moure and Fu's form in three ways:

- The flux is Fick's law in the vapor mole fraction at uniform pressure, $-(D_v/T)\nabla(\rho_vT)=-D_v\nabla\rho_v-D_v\rho_v\nabla T/T$ [S038.S1]. The $\nabla T/T$ part changes a thermally driven flux by 3.3 % at 193.15 K and 4.7 % at 273.15 K, so we keep it [S038.S2].
- The mobility tensor $\mathsf M$ replaces an antitrapping current. Its eigenvalues lie in $[a_g,1]$ [S078.S1]: along $\nabla\phi$ it raises the diffusivity from $a_gD_v$ toward $D_v$ inside the interface, and perpendicular to $\nabla\phi$, along the interface, it leaves $a_gD_v$. On the equilibrium profile it gives the first-order inner vapor profile that an antitrapping current derived earlier in the run was built to give [S078.S4, S078.S5]. Moure and Fu use no antitrapping current and discuss the condition $\varepsilon<D\beta'$ of Kaempfer and Plapp under which none is needed (their Section 3.2).
- The storage carries the weight $w$ with floor $\delta_w$ and the gas factor $a_g$ with floor $\delta_a$ (Eq. 9).

There is no temporal scaling factor of the kind Moure and Fu use ($\xi_v$ and $\xi_T$, their Section 3.1): every storage term enters with its physical coefficient [M: equations].

#### 2.2.4. Smoothed grain geometry

The pore mask $P_m$ is a 0/1 field on the mesh nodes [M: aux]. We smooth it by a screened Poisson equation with the smoothing length $\ell_s$ [M: equations.psi_s]:
$$
\psi_s-\ell_s^2\,\nabla^2\psi_s=P_m,\qquad \nabla\psi_s\cdot\boldsymbol\nu=0\ \text{or periodic on}\ \partial\Omega . \tag{7}
$$
Eq. 7 has no time derivative. Because $P_m$ does not change in time, $\psi_s$ does not change after the first solve [S091.S1, carried over]. By the maximum principle $0\le\psi_s\le1$, and $\int_\Omega\psi_s\,dV=\int_\Omega P_m\,dV$, since Eq. 7 integrates to this identity under no-flux or periodic boundaries. $\ell_s$ filters the voxel staircase of the mask; the sharpening of Section 2.3 then restores a wall of width $\xi_g$.

### 2.3. Phase-dependent functions

**Wall indicator and its sharpening.** The indicator used in Eqs. 1 to 6 is a pointwise, monotone sharpening of $\psi_s$ with exponent $m=\ell_s/\xi_g$ [M: S_sh, m_sh]:
$$
S=S_m(\psi_s)=\begin{cases}0, & \psi_s<0,\\ \tfrac12\,(2\psi_s)^m, & 0\le\psi_s\le\tfrac12,\\ 1-\tfrac12\,(2-2\psi_s)^m, & \tfrac12\le\psi_s\le1,\\ 1, & \psi_s>1.\end{cases} \tag{8}
$$
The model file writes this as one product of clamped terms, $\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\,\big(1-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m\big)$. For $0\le\psi_s\le\tfrac12$ the second factor equals $\tfrac12$, for $\tfrac12\le\psi_s\le1$ the first equals 1, and outside $[0,1]$ the product is 0 or 1, so the product reduces to the branches above. Near a flat wall the smoothed field is exponential with decay length $\ell_s$, and the power $m$ shortens it to $\xi_g$: with $d$ the signed distance from the wall, positive into the pore, $S=\tfrac12e^{d/\xi_g}$ for $d<0$ and $1-\tfrac12e^{-d/\xi_g}$ for $d>0$ [S049.S7, carried over]. $S$ is therefore small inside a grain but not zero. The sharpening is a construction of the derivation with no literature source [carried over].

**Storage weight and gas factor.** [M: w_wt, a_g]
$$
w=\delta_w+(1-\delta_w)\,S,\qquad a_g=\delta_a+(1-\delta_a)\,\min\big(\max(1-\phi,0),1\big). \tag{9}
$$
$w$ differs from $S$ by $w-S=\delta_w(1-S)\le10^{-6}$. $a_g$ is the gas fraction $1-\phi$ clamped to $[0,1]$ and floored at $\delta_a$; for $0\le\phi\le1$, $a_g=1-\phi+\delta_a\phi$. Moure and Fu also regularize their phase-dependent functions $\rho$, $c_p$, $K$ and $\rho_{SE}$ (their Section 3.3 and Supporting Information Section 2.5). The floors here are $\delta_w=10^{-6}$ and $\delta_a=10^{-5}$, each chosen inside an admissible range derived in the run [S087.S6, S087.S7; carried over].

**Heat capacity and conductivity.** [M: C_v, k_v]
$$
C=\rho_ic_i\,w\phi+C_g\,w(1-\phi)+\rho_rc_r\,(1-w), \tag{10}
$$
$$
k=k_i\,w\phi+k_a\,w(1-\phi)+k_r\,(1-w). \tag{11}
$$
As in Moure and Fu's Eq. 13, the conductivity is a phase-weighted average. The heat capacity averages the volumetric heat capacities $(\rho c)_l$, where they multiply an averaged density by an averaged specific heat. The weight here is $w$ in place of $S$: with $\phi_l$ from Eq. 1, $w\phi=\phi_i+\delta_w(1-S)\phi$, so Eqs. 10 and 11 equal $\sum_l\phi_l(\rho c)_l$ and $\sum_l\phi_lk_l$ to within $\delta_w$. The volumetric heat capacity of the pore air is the ideal-gas air density at $p_a$ and $T_0$ times $c_a$, $C_g=p_aM_ac_a/(k_BN_AT_0)$, evaluated once at $T_0$ [M: C_g]. Linear interpolation of $k$ across the ice-gas interface leaves a temperature jump of order $W$; Section 3 bounds $W$ so that the resulting heat-flux error stays below 5 % for gas layers at least 25 $\mu$m thick [S042.S9, S048.S4; carried over].

**Vapor diffusivity, saturation density and interface coefficients.** All are evaluated at the local temperature $T$ in kelvin [M: D_v, P_vs, rho_vs, beta_sub, d_0]:
$$
D_v(T)=D_{v0}\Big(\frac{T}{T_{v0}}\Big)^{n_v}, \tag{12}
$$
$$
P_{vs}(T)=P_1\exp\Big(\frac{k_{p0}}{T}+k_{p1}+k_{p2}T+k_{p3}T^2+k_{p4}T^3+k_{p5}\ln\frac{T}{T_1}\Big),\qquad \rho_{vs}(T)=\frac{m_w\,P_{vs}(T)}{k_B\,T}, \tag{13}
$$
$$
\beta_{sub}(T)=\frac{1}{\alpha_c}\sqrt{\frac{2\pi m_w}{k_BT}},\qquad d_0(T)=\frac{\gamma_{iv}\,m_w}{\rho_i\,k_B\,T}. \tag{14}
$$
$D_{v0}=2.178\times10^{-5}$ m$^2$ s$^{-1}$ at $T_{v0}=273.15$ K, with $n_v=1.81$, at 1 atm; Eq. 12 has the form of Moure and Fu's Eq. 15 with the temperature in kelvin. $P_{vs}$ is the saturation vapor pressure over flat ice; Eq. 13 has the form of Moure and Fu's Eq. 8, with $P_1=1$ Pa and $T_1=1$ K. We convert $P_{vs}$ to a density with the ideal-gas law, where Moure and Fu use the mixing-ratio form $0.62\,\rho_aP_{vs}/(P_a-P_{vs})$ of their Eq. 7. $\beta_{sub}$ is the Hertz-Knudsen kinetic coefficient (s m$^{-1}$), with $m_w$ the mass of a water molecule, $k_B$ the Boltzmann constant and $\alpha_c$ the condensation coefficient. $d_0$ is the capillary length.

### 2.4. Gibbs-Thomson condition and attachment kinetics

The model is built to reproduce a sharp-interface problem [S038.S5 to S038.S7]. On the ice surface, with $v_n$ the normal velocity (positive for growth), $\mathbf n$ the unit normal from ice into gas and $\chi=\nabla\cdot\mathbf n$ the curvature (positive for convex ice; the sum of the principal curvatures in 3D),
$$
\rho_v=\rho_{vs}(T)\,\big(1+d_0\chi\big)+\rho_i\,\beta_{sub}\,v_n,\qquad\text{that is}\qquad \frac{\rho_v-\rho_{vs}(T)}{\rho_{vs}(T)}=d_0\chi+\frac{\rho_i}{\rho_{vs}}\,\beta_{sub}\,v_n . \tag{15}
$$
The second form, obtained by dividing by $\rho_{vs}$, is Moure and Fu's Eq. 20. Their $\beta_{sub}$ corresponds to our $(\rho_i/\rho_{vs})\beta_{sub}$, because ours is the Hertz-Knudsen coefficient in s m$^{-1}$. The interface also satisfies the water balance $(\rho_i-\rho_v)v_n+\mathbf j_v\cdot\mathbf n=0$ and the energy balance $\rho_iL_{sub}v_n=k_i\partial_nT_i-k_a\partial_nT_g+(\rho_ic_i-C_g)(T-T_0)v_n$, with $\mathbf j_v=-(D_v/T)\nabla(\rho_vT)$ the vapor flux in the gas [S038.S6, S038.S7]. At equilibrium ($v_n=0$), Eq. 15 is the Gibbs-Thomson equation: the vapor over a convex ice surface is supersaturated by $d_0\chi$.

An asymptotic analysis of the grain-free Eqs. 2 and 5 to first order in $W\chi$ and $Wv_n/D_v$, of the one-sided type used for alloy solidification, gives the interface condition [S041.S10]
$$
\rho_{v,i}=\rho_{vs}+\frac{\sqrt2\,\rho_{vs}}{6\lambda_c}\Big(W\chi+\frac{\tau_\phi v_n}{W}\Big)-(\rho_i-\rho_{v,i})\,a_k\,\frac{Wv_n}{D_v}, \tag{16}
$$
with $\rho_{v,i}$ the vapor density at the interface. (The derivation cites Karma (2001) and Echebarria et al. (2004) for the method; we did not open them.) Matching the curvature term of Eq. 16 to Eq. 15 gives the coupling constant, and matching the velocity terms gives the relaxation time [S041.S11, S041.S12; M: lam_c, tau_S041]:
$$
\lambda_c=\frac{\sqrt2\,W}{6\,d_0(T)},\qquad \tau_\phi^{(0)}=\frac{W^2}{\rho_{vs}\,d_0}\Big[\rho_i\,\beta_{sub}+a_e\,(\rho_i-\rho_{vs})\,\frac{W}{D_v}\Big]. \tag{17}
$$
The factor $\sqrt2/6=\int(d\phi_0/d\eta)^2d\eta$ is the reduced surface energy [S041.S8]. The constant $a_k=\hat F-\hat K=0.5539003$ is the difference between the extrapolation integral $\hat F=\int_0^\infty\phi_0\,d\eta=(\sqrt2/2)\ln2$ and the solvability integral $\hat K=-0.0637712$ [S041.S7 to S041.S9]. It equals the product $a_1a_2$ of Echebarria et al. (2004, p. 11), with $a_1=5\sqrt2/8$ and $a_2=0.6267$, as checked by the user: $(5\sqrt2/8)(0.6267)=0.5539$ to the four digits given for $a_2$. The model uses $a_e=a_k-(\pi/4)\delta_a$ [M: a_e]; the mobility tensor of Eq. 6 shifts $\hat F$ by $(\pi/4)\delta_a$ and leaves $\lambda_c$ unchanged [S078.S6]. Replacing $\rho_{v,i}$ by $\rho_{vs}$ in the last term of Eq. 16 leaves a relative kinetic error of order $10^{-5}$ [S041.S13]. Both terms of $\tau_\phi^{(0)}$ are positive, so Eq. 17 gives a positive relaxation time for every $\alpha_c$ from $10^{-4}$ to 1. The kinetic term has not yet been tested. Because $\rho_{vs}$, $d_0$, $\beta_{sub}$ and $D_v$ are evaluated at the local $T$, Eq. 15 is meant to hold at the local temperature; the equilibrium part has been tested at $-20$ and $-60\,^\circ$C (Status). Moure and Fu note that their formulation recovers their Eq. 20 only in certain parameter regimes (their Sections 2.4 and 3.2).

The analysis assumes $\lambda_c|U|\ll1$. At larger supersaturation, the planar traveling wave of Eq. 2 moves slower than Eq. 15 predicts, by about $2s^2$ in relative terms, with $s=\lambda_cU$ [S049.S2, S049.S3; carried over]. The model corrects this with a fitted ratio $Q$ of a clipped tilt, for which Moure and Fu's model has no counterpart [M: s_bar, Q_s, tau_phi]:
$$
\tau_\phi=\frac{\tau_\phi^{(0)}}{Q(\bar s)},\qquad \bar s=\min\big(\max(\lambda_cU,-s_{cap}),s_{cap}\big),\qquad Q(s)=1+q_2s^2+q_4s^4+q_6s^6+q_8s^8, \tag{18}
$$
with $s_{cap}=0.5$ and the coefficients of Table 1. The fit is within $3.8\times10^{-4}$ of the computed ratio on $|s|\le0.5$ [S087.S3, carried over]. The clip and the fit are constructions of the derivation with no literature source [carried over].

### 2.5. Grains and wetting

The grains enter in three places. First, $S$ weights the gradient term, the double well, the coupling term and the water flux, so the phase-field and water fluxes decay into a grain with $S$; the wall width $\xi_g$ is bounded above to limit the vapor leak through the thinnest grain (Section 3). Second, $w$ weights the storage terms; deep in a grain the rate factor $S/w$ goes to zero, so $\phi$ changes little from its initial value 0 there [S043.S12]. Third, $C$ and $k$ include the grain, so heat is stored in and conducted through grains. With no grains ($P_m\equiv1$, so $S=w=1$), the equations reduce term by term to the grain-free ones [S043.S7, carried over].

**Wetting and the contact angle.** The wall term of Eq. 3 is the wall energy of the grain surface written as a volume integral over the diffuse wall [S046.S1 to S046.S3, carried over]. Its jump between ice and gas is $H[f_w(1)-f_w(0)]=-\gamma_{iv}\cos\theta$, which equals $\gamma_{ri}-\gamma_{rv}$ when $\theta$ satisfies Young's law $\gamma_{iv}\cos\theta=\gamma_{rv}-\gamma_{ri}$, with $\gamma_{rv}$ and $\gamma_{ri}$ the grain-vapor and grain-ice surface energies [S038.S9]. On a flat wall, a planar ice surface that meets the wall at $\theta$ solves the stationary Eq. 2 exactly, for any $W$ and $\xi_g$ [S046.S5; carried over]. As $W\to0$ the recovered angle equals $\theta$; at finite $W$ the leading error in $\cos\theta$ is proportional to $\cos^2\theta\,W^2\chi_c/\xi_g$, with $\chi_c$ the ice curvature at the contact line, and it vanishes at $90^\circ$ [S046.S9, S046.S10; carried over]. The contact angle is a run condition from $20^\circ$ to $160^\circ$ [M: theta]. No test has measured it yet.

**No gas layer at the ice-grain contact.** Three properties of the continuous Eqs. 1 and 2 bear on a spurious gas layer where ice meets a grain. None has been tested on its own.

1. The air fraction $\phi_a=S(1-\phi)$ is not a remainder of two diffuse fields. It is nonnegative wherever $\phi\le1$, and the continuous Eq. 2 keeps $0\le\phi\le1$ by a first-touch argument, because $f'$, $g'$ and the wetting term all vanish at $\phi=0$ and $\phi=1$ [S043.S9, S047.S10].
2. Ice that fills the whole domain is a steady state. For $\phi\equiv1$, every term of Eq. 2 vanishes for any $S$, $U$, $T$ and $\theta$: $f'(1)=g'(1)=0$, the wetting term is proportional to $\phi(1-\phi)$, $G_{lim}$ is proportional to $\max(\partial_t\phi,0)$, and $\nabla\phi=0$ [S043.S11; M: equations.phi]. Vapor enters Eq. 2 through the coupling term $\lambda_cSg'(\phi)U$, which is zero in bulk ice, and through $\tau_\phi$ and $G_{lim}$, which multiply $\partial_t\phi=0$. This requires $\phi=1$ inside the grain as well. Grains start at $\phi=0$, so ice against a grain has a $\phi$ transition in the wall layer, which this property does not cover.
3. A gas film between ice and grain cannot be stationary. For a flat wall, a flat ice surface parallel to it and $U=0$, multiplying the stationary one-dimensional Eq. 2 (with the exact $|\nabla S|$ and no limiter) by $\partial_y\phi$ gives [S047.S2]
$$
\frac{d}{dy}\Big[S\Big(\frac{W^2}{2}\phi_y^2-f\Big)\Big]=-S_y\Big[\tfrac12\big(W\phi_y+\sqrt2\cos\theta\,\phi(1-\phi)\big)^2+\sin^2\theta\,f(\phi)\Big]. \tag{19}
$$
Integrating over the line, with the bracket nonnegative and $S_y>0$, forces $\phi\equiv1$ when $\sin\theta\ne0$: no flat gas film of any thickness is stationary for $\theta$ strictly between $0^\circ$ and $180^\circ$, for any $W$ and $\xi_g$ [S047.S3]. The energy of such a gap falls as it closes, with slope $\gamma_{iv}(1+\cos\theta)S'(h)>0$ in the limit $W/\xi_g\to0$, where $h$ is the position of the ice surface; the drive is weakest at $160^\circ$ [S047.S4]. The same argument shows that the only stationary state of this kind with ice in the pore has $\phi=1$ through the wall.

These results hold for the continuous equations under the stated conditions. They do not cover curved grains, the floor in $|\nabla S|_n$, the growth limiter, driven growth, or the discrete solution. At a contact line, gas can still sit below the nominal wall in a foot of length at most $(\xi_g|\cos\theta|+0.49W)/\sin\theta$ [S047.S8], and the ice inside a grain is at most $\xi_g/2+\delta_wb_g$ per unit wall area, with $b_g$ the grain thickness [S047.S9].

**Earlier formulations.** The project's sources document two ways in which earlier formulations produced spurious air. In the three-phase formulation, air was the remainder $1-\phi_i-\phi_s$ of separately evolving ice and sediment fields; an explicit, periodic toy solve without vapor gave negative air fractions on curved grains, down to $-0.036$ at a grain radius of five times that model's interface-width parameter. In the solver of May 2026, a vapor penalty that acted on the whole solid, together with a missing time-scale factor, a wrong initial vapor density inside the solid and a finite-difference Jacobian, made Newton's method overshoot and drove the ice fraction below zero. The present model has no vapor penalty and no temporal scale factor, and its air fraction is not a remainder of two fields. Its Jacobian is generated analytically, but at the initial state of the grain test it fails the finite-difference check (Status), and the model sets no initial vapor density inside grains of its own. In the closed-box test with a grain, $\phi$ still rose to $1.012$ at pore nodes, so the unclamped air fraction was negative there, no lower than $-0.012$ (Status). The hand-written solver now in use keeps grains outside the domain; no source we opened shows it producing a gas layer, and we did not search its run records for one. Moure and Fu note that a spurious third phase can appear at a two-phase boundary when their surface-tension coefficients differ, and reduce it with a $\Lambda$ term (their p. 7812). Here the grain fraction is fixed and one field divides the pore space, so no third field can appear at an ice-gas interface.

## 3. Numerical implementation

**Discretization.** We solve Eqs. 2, 4, 5 and 7 with the finite element library PetIGA on a uniform mesh of quadratic, $C^1$-continuous B-splines (`-p 2 -C 1` in the solver options of the test runs). Each equation is assembled in the weak form of $F_0-\nabla\cdot\mathbf F_1=0$: the residual at basis function $N_a$ is $N_aF_0+\nabla N_a\cdot\mathbf F_1$ (`docs/run3/code_tutorial.md`, Section 1). A boundary without a Dirichlet value carries zero normal flux. A closed boundary is therefore no-flux for all fields and acts on the ice as a $90^\circ$ wall; a held temperature or vapor density is a Dirichlet condition on that field [S050.S11, carried over].

**Time stepping and solvers.** Time integration is implicit, with PETSc's generalized-$\alpha$ method (`TSALPHA`) at spectral radius 0.5 (code tutorial, Section 5; `solver.opts` of the test runs). All terms of the model file are evaluated at the new time level. The nonlinear system is solved by Newton's method with a full-step line search and a per-field convergence test, the linear systems by BiCGStab with an additive Schwarz preconditioner and incomplete LU factorization, and the time step adapts to the number of Newton iterations (`solver.opts` of the test runs).

**Generated code.** The model is written once, as data: the model file lists the fields, constants, helper functions and, for each field, $F_0$ and $\mathbf F_1$ [M]. A generator (`scripts/model_development/codegen/codegen.py`) turns it into C functions that evaluate $F_0$, $\mathbf F_1$ and their analytic derivatives with respect to each field, its time derivative and its gradient. The derivatives are formed by the chain rule through the named helper functions, with common subexpressions eliminated; $\min$, $\max$ and $|\cdot|$ are differentiated as steps, with value 0 at the kink (code tutorial, Section 2). No C code of the model is written by hand.

**Resolution lengths.** The model has three numerical lengths: the interface width $W$, the wall width $\xi_g$ and the smoothing length $\ell_s$. Each is declared with lower and upper bounds derived from error estimates, a chosen value and a rule of one element per length; the mesh spacing $h$ is the smallest chosen value [M: W, xi_g, ell_s; M note 5]:

| Length | Lower bounds | Upper bounds | Value |
|---|---|---|---|
| $W$ | $h$ | $\sqrt{\epsilon_\chi}R_{min}$; $\dfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)}$; $\dfrac{\epsilon_q\ell_T}{2G_g}$; $\dfrac{6s_{cap}\,d_0(273.15\,\mathrm K)}{\sqrt2\,U_{i,max}}$ | $W=h$; admissible range $[0.150,0.186]\,\mu$m |
| $\xi_g$ | $h$; $\dfrac{(\pi^2-6)\ln2}{12}\,\dfrac{\cos^2\theta\,W^2\chi_c}{\epsilon_\theta\sin\theta}$ | $\dfrac{\epsilon_q\ell_T}{2m_{ra}}$; $\dfrac{b_{min}}{x_{leak}}$ | $\xi_g=h$; admissible range $[0.150,0.1665]\,\mu$m |
| $\ell_s$ | $h$; $\xi_g$ | $\sqrt{hR_{g,min}}$; $\ell_{st}$; $\ell_{sl}$ | $\ell_s=\sqrt{hR_{g,min}}=0.612\,\mu$m |

The admissible ranges are those evaluated in the derivation over $-80$, $-40$ and $0\,^\circ$C [Deriv., line 64]; we recomputed the upper ends from the bounds in the model file. The bounds keep, in turn: the curvature error $(W\chi)^2$ below $\epsilon_\chi$ for ice radii down to $R_{min}$; the heat-flux errors from the conductivity jump ($J_k$) and from the temperature offset seen by the phase field ($G_g$) below $\epsilon_q$ for gas layers at least $\ell_T$ thick; the tilt $\lambda_cU$ inside the fitted range $s_{cap}$ at $0\,^\circ$C for interface supersaturations up to $U_{i,max}$; the contact-angle error below $\epsilon_\theta=2^\circ$; the heat resistance of grain-air walls ($m_{ra}$) and the vapor leak through grains of thickness $b_{min}$ ($x_{leak}$); and the shift of curved walls by smoothing [S048, S087, S091; carried over]. With $h=0.15\,\mu$m, $W=\xi_g=h$ and $\ell_s=\sqrt{hR_{g,min}}$ with $R_{g,min}=2.5\,\mu$m, the sharpening exponent is $m=\ell_s/\xi_g=4.08$. The design sample of $90\times48\,\mu$m then has $600\times320$ elements [M note 5]. Three lower bounds on $\xi_g$ that concern the test geometry (grain curvature, the angle-error trend and the contact foot) are left out of the resolution bounds and treated as minimum sizes of the test geometry [M note 3].

**How many elements resolve an interface.** $W=h$ means that the length $W$ is one element. The profiles are wider than $W$. Between the levels 0.05 and 0.95, the $\phi$ profile of Section 2.2.1 spans $2\ln19\,W/\sqrt2=4.16\,W$, and the flat-wall profile of $S$ spans $2\ln10\,\xi_g=4.6\,\xi_g$. In the test runs these bands measured 4.4 to 4.5 elements for $\phi$ and 4.7 elements for $S$ [`profile_diagnostics.json` in each water-test run folder, from `studies/run3_tests/profile_diagnostics.py`]. For the next tests we plan 5 to 10 elements across the 0.05 to 0.95 band of $\phi$, that is $h=0.42\,W$ to $0.83\,W$. The present mesh, $h=W$, is just below that range.

**Jacobian self-test.** The solver compares the assembled Jacobian times a random direction with central finite differences, in the fields, in their time derivatives, and in both (code tutorial, Section 8). The test passes when the worst relative difference is below $10^{-6}$.

### Table 1. Parameters

| Symbol | Meaning | Value | Source |
|---|---|---|---|
| $\rho_i$ | ice density | 919 kg m$^{-3}$ | [M: rho_i] (parameters.json) |
| $c_i$ | specific heat of ice | 1960 J kg$^{-1}$ K$^{-1}$ | [M: c_i] |
| $k_i$ | conductivity of ice | 2.29 W m$^{-1}$ K$^{-1}$ | [M: k_i] |
| $k_a$ | conductivity of pore air | 0.02 W m$^{-1}$ K$^{-1}$ | [M: k_a] |
| $c_a$ | specific heat of air at constant pressure | 1044 J kg$^{-1}$ K$^{-1}$ | [M: c_a] |
| $M_a$ | molar mass of dry air | 0.0289644 kg mol$^{-1}$ | [M: M_a] |
| $p_a$ | pore gas pressure | 101325 Pa | [M: p_a] |
| $\rho_r$, $c_r$, $k_r$ | density, specific heat and conductivity of the grain (basalt) | 2900 kg m$^{-3}$; 840 J kg$^{-1}$ K$^{-1}$; 1.7 W m$^{-1}$ K$^{-1}$ | [M: rho_r, c_r, k_r] |
| $L_{sub}$ | latent heat of sublimation | $2.83\times10^6$ J kg$^{-1}$ | [M: L_sub] |
| $\gamma_{iv}$ | ice-vapor surface energy | 0.109 J m$^{-2}$ | [M: gamma_iv] |
| $m_w$ | mass of a water molecule | $2.9915\times10^{-26}$ kg | [M: m_w] |
| $k_B$, $N_A$ | Boltzmann and Avogadro constants | $1.380649\times10^{-23}$ J K$^{-1}$; $6.02214076\times10^{23}$ mol$^{-1}$ | [M: k_B, N_A] |
| $k_{p0},\dots,k_{p5}$ | coefficients of $P_{vs}$, Eq. 13 | $-5865$ K; 22.24; 0.01375 K$^{-1}$; $-3.403\times10^{-5}$ K$^{-2}$; $2.697\times10^{-8}$ K$^{-3}$; 0.6918 | [M: k_p0 to k_p5] |
| $D_{v0}$, $T_{v0}$, $n_v$ | vapor diffusivity law, Eq. 12 | $2.178\times10^{-5}$ m$^2$ s$^{-1}$; 273.15 K; 1.81 | [M: D_wa0, T_wa0, n_wa] |
| $T_0$ | run temperature | $-80$ to $0\,^\circ$C | run condition [M: temp0]; range from the derivation's assumption A1 [Deriv., line 29] |
| $\alpha_c$ | condensation coefficient | $10^{-4}$ to 1 | run condition [M: alpha_c] |
| $\theta$ | Young contact angle of ice on the grain | $20^\circ$ to $160^\circ$ | run condition [M: theta] |
| $\delta_w$ | storage-weight floor | $10^{-6}$ | [M: delta_w] (S087) |
| $\delta_a$ | gas-factor and projector floor | $10^{-5}$ | [M: delta_a] (S087) |
| $a_k$; $a_e$ | thin-interface kinetic constant; with the projector shift | 0.5539003; $a_k-\pi\delta_a/4$ | [M: a_k, a_e] (S041, S078) |
| $c_g$ | tilting-function factor | 30 | [M: c_g] (S087) |
| $\epsilon_v$ | limiter threshold | $10^{-3}$ | [M: eps_v] (S087) |
| $n_\rho$, $R_{ref}$ | limiter floor, $\epsilon_\rho=d_0(T_0)/(n_\rho R_{ref})$ | 100; 24 $\mu$m | [M: n_rho, R_ref] (S087) |
| $s_{cap}$ | tilt clip and range of the $Q$ fit | 0.5 | [M: s_cap] (S087) |
| $q_2,q_4,q_6,q_8$ | coefficients of $Q(s)$, Eq. 18 | 1.9582; $-7.5986$; 24.7965; $-34.8477$ | [M: q_2 to q_8] (S087) |
| $h$ | mesh spacing (design sample) | 0.15 $\mu$m | [M: h_m] |
| $W$, $\xi_g$ | interface width; wall width | $h$; $h$ | [M: W, xi_g] |
| $\ell_s$ | smoothing length | $\sqrt{hR_{g,min}}$ with $R_{g,min}=2.5\,\mu$m | [M: ell_s, R_gmin] |
| $\epsilon_\chi$, $R_{min}$ | curvature tolerance; smallest ice radius | 0.04; 2.5 $\mu$m | [M: eps_chi, R_min] (S087) |
| $\epsilon_q$, $\ell_T$ | heat-flux tolerance; thinnest gas layer | 0.05; 25 $\mu$m | [M: eps_q, ell_T] (S087) |
| $J_k$, $G_g$, $m_{ra}$ | jump, gas-gradient and wall-resistance coefficients | 3.352; 3.36120802; 3.75318304 | [M: J_k, G_g, m_ra] (S087, S091) |
| $U_{i,max}$ | largest interface supersaturation | 0.008 | [M: U_imax] (S087) |
| $\chi_c$ | ice curvature at a contact line | $2\times10^5$ m$^{-1}$ | [M: chi_c] (S087) |
| $b_{min}$, $x_{leak}$ | thinnest grain or throat; root of the leak law | 5 $\mu$m; 15.614 | [M: b_min, x_leak] (S087, S091) |
| $\ell_{st}$, $\ell_{sl}$ | thin-feature and leak bounds on $\ell_s$ | 1.598 $\mu$m; 2.508 $\mu$m | [M: ell_st, ell_sl] (S091) |

## Status

**Tested so far.**

- *Code generation.* For the model step's copy of the model, generation, build and Jacobian self-test passed [`runs/model-development/full-run/20261125-201254/steps/S110_codegen/code.json`].
- *Jacobian self-test at a random state.* Worst relative difference $1.72\times10^{-7}$ (field $\rho_v$), below the $10^{-6}$ tolerance, at $\alpha_c=10^{-2}$, $\theta=1.2$ rad and $W=\xi_g=0.15\,\mu$m [S110 code.json]. At the initial state of the closed-box test with a sharp grain, the same self-test gave $9.9\times10^{-5}$ in the $\rho_v$ columns, above the tolerance [R: R3W_JAC, `2026-11-29_run3_R3W/R3W_JAC/20261129-085748.json`]. The cause is not known yet.
- *Gibbs-Thomson equilibrium at $-20\,^\circ$C.* This test checks the vapor level at which the gas around an ice disk settles, against $d_0/R$; it does not test the interface velocity or the attachment kinetics. In a closed box without grains, at $\alpha_c=10^{-3}$ and $h=W=\xi_g\approx0.15\,\mu$m, run to $2\times10^4$ s, the settled supersaturation differs from $d_0/R$ by $-0.15$ % at $R=5\,\mu$m and by $-0.27$ % at $R=10\,\mu$m, against an 8 % tolerance [R: R3GT_R5, R3GT_R10, `2026-11-29_run3_GT/`].
- *Gibbs-Thomson equilibrium at $-60\,^\circ$C.* The same test with a 5 $\mu$m disk at $-60\,^\circ$C, run to $1.36\times10^6$ s: the settled supersaturation is $2.407\times10^{-4}$ against $d_0(-60\,^\circ\mathrm C)/R=2.411\times10^{-4}$, a difference of $-0.155$ % [R: R3GT_R5_m60, `check_GT_recheck.json`]. A second run with the model's reference temperature $T_0$ set to $-20\,^\circ$C (its `gen_info.txt` records `temp0 -20`) and the gas at $-60\,^\circ$C gives the same $-0.155$ %. A model with $\rho_{vs}$ and $d_0$ fixed at $T_0$ would settle near $d_0(-20\,^\circ\mathrm C)/R=2.030\times10^{-4}$. So the equilibrium condition is evaluated at the local temperature [R: `2026-11-29_run3_GT_m60_T0m20/`, `check_GT_recheck.json`].
- *Water.* A closed $20\times20\,\mu$m box with a sharp grain, an ice lens on it and gas at 90 % of saturation, at $-20\,^\circ$C, $\alpha_c=10^{-3}$, $\theta=90^\circ$ and $h=W=\xi_g=0.149\,\mu$m, run for 20 s. The gas reached saturation; the vapor exchange was over by $t=2.2$ s [R: R3W; `exact_integrals.json`, `gas_rho_v`]. The model's own stored water $\int m\,dV$ changed by $3.1\times10^{-17}$ kg m$^{-1}$, 0.11 % of the $2.75\times10^{-14}$ kg m$^{-1}$ of water that changed phase [Cons., `model_water_change_over_exchange`]. Counted through the clamped output fractions, the water changed by $-21$ times the exchange with the solver's quadrature and by $-338$ times with the test's nodal sum ($-11$ and $-121$ times with $\xi_g=2h$), so the water test fails [Cons.; R: R3W, `2026-11-29_run3_R3W_xi2h/R3W/20261129-123904.json`].
- *Energy.* In the same test the model's own stored energy changed by $2.73\times10^{-9}$ J m$^{-1}$, 3.5 % of the latent heat of the water that changed phase (2.2 % with $\xi_g=2h$) [Cons., `model_energy_change_over_latent`]. After the exchange stopped at $t=2.2$ s, the energy kept rising at about $1.4\times10^{-10}$ J m$^{-1}$ s$^{-1}$ to $t=20$ s, while the water stayed flat [`exact_integrals.json`, `e_t`, `m_t`]. The cause is not known.
- *Out-of-range $\phi$.* $\phi$ stayed within $4\times10^{-8}$ of $[0,1]$ up to $t=10^{-6}$ s. By $t=2.2$ s it had left $[0,1]$. Below 0, it reached $-0.040$ at the end of the run, only at grain nodes ($P_m=0$); at pore nodes its minimum was $-1.2\times10^{-8}$. Above 1, it reached $1.012$ at pore nodes. There the unclamped air fraction $S(1-\phi)$ is negative, no lower than $-0.012$ because $S\le1$; the output fractions are clamped and do not show it [Cons.; `phi_range.json`]. The pore nodes above 1 lie 2 to 4 nodes from the mask edge, where $\psi_s$ is 0.67 to 0.83, and at Gauss points the range is $-0.0125$ to $1.0042$ [`profile_diagnostics.json`]. With $\xi_g=2h$ the end minimum was $-0.028$, about 31 % smaller, and the maximum was unchanged at $1.012$ [Cons.].

**Not yet tested.** Attachment kinetics (interface velocity); temperature gradients; the ice-grain contact angle; the absence of a gas film at an ice-grain contact; coarsening; mesh and time-step convergence; 3D; energy conservation without a grain (a test is defined in `studies/run3_tests/tests.json`, and no result was found); and comparison with the laboratory's earlier simulations.

## Open points

1. **Records.** The out-of-range $\phi$ (node positions, $\psi_s$ there, Gauss-point range) and the measured band widths of $\phi$ and $S$ are saved in `profile_diagnostics.json` in each water-test run folder; the water and energy integrals in `studies/run3_tests/results/R3W_conservation_2026-11-29.json`. The run folders are in a scratch area marked to be kept; they are not in the repository.
2. **The failed water test.** Counted through the clamped output fractions, the water changes by $-21$ times the exchange (solver quadrature) while the model's own water changes by 0.11 %. That the clamping of $\phi$ explains the difference is our inference and has not been checked.
3. **Jacobian at the grain test's initial state.** There the $\rho_v$ columns differ from finite differences by $9.9\times10^{-5}$, against $1.7\times10^{-7}$ at a random state. Kinks of the clamps, the floor $\rho_{fl}$, or a step size unsuited to $\rho_v$ of order $10^{-4}$ kg m$^{-3}$ are candidates; none has been tested.
4. **Exactness of the storage terms outside $[0,1]$, and the energy drift.** The model file's time derivatives (`dm_dt`, `de_dt`) take the derivative of the clamp in $a_g$ as 1 [M note 4]. Where $\phi$ leaves $[0,1]$, they are no longer the exact time derivatives of $m$ and $e$ (our algebra on the model file). The derivation assumes that the declared bounds on $\phi$ reject such states as domain errors [Deriv., line 140]; in the water test they did not. The test runs pass `-gen_bounds_margin 0.05` (`studies/run3_tests/tests.json`); it widens the accepted range by 5 % of the bound span, to $[-0.05,1.05]$ for $\phi$ (`src/assembly_generated.c`, lines 88-89), which is why these states were accepted. Whether this causes the energy drift has not been checked.
5. **Earlier spurious air.** That the three-phase formulation of doc 18 ("F1") had air as the remainder $1-\phi_i-\phi_s$ rests on `docs/model_description.md` lines 43-47 (the four-field three-phase model) and on doc 18's references to separate ice and sediment fields (lines 33, 37, 63); doc 18 does not define F1 in one place. Its toy solve showed a negative air fraction, "not a positive film" (doc 18, line 33). The full "curvature-residual mechanism (H1)" is in doc 14, section 8, of the archived practice round, which we did not read. `docs/model_description.md` section 13 calls the May 2026 run "the 2-phase formulation", while the penalty it describes acts on ice plus sediment.
6. **Literature not opened.** We did not open Li et al. (2009), Yu, Chen and Thornton (2012), Echebarria et al. (2004), Karma (2001), or Moure and Fu's Supporting Information. The value of $a_1a_2$ rests on the user's check. Whether the $P_{vs}$ coefficients and $D_{v0}$ are Moure and Fu's values (their SI Table S2 and Eq. 15) is not checked here; only the functional forms were compared with their printed Eqs. 8 and 15.
7. **Derivation steps carried over.** Statements tagged "carried over" come from `methods_draft.md` and were not reopened for this draft [S039, S042, S046, S048, S049, S050, S071, S087, S091, S107]. The steps reopened are [S038, S041, S043.S11, S043.S12, S047, S078.S1 to S078.S6].
8. **Parameter provenance.** The previous draft reports that `parameters.json` flags $c_a=1044$ J kg$^{-1}$ K$^{-1}$ against about 1004 for dry air, marks $M_a$ "to be checked", and marks the basalt values as unverified handbook values. We did not reopen `parameters.json`.
9. **Resolution.** The present mesh gives about 4.2 elements across the 0.05 to 0.95 band of $\phi$, just below the 5 to 10 planned for the next tests, and $\phi$ leaves $[0,1]$ within a few nodes of the grain wall. With $\xi_g=2h$ the undershoot at grain nodes shrank, but the overshoot in the pore did not; a mesh-convergence test is needed before the resolution rule is fixed. The grain-curvature bound needs grain radii of at least 3.0 $\mu$m at $\xi_g=h$, while the smallest grains of the brief have a 2.5 $\mu$m radius [M: xi_g description].
