# Methods (draft): a pore-scale phase-field model of ice, vapor and heat in a granular regolith

Draft for the author, 2026-11-29. It describes the model written by the agentic run 3 (run `20261125-201254`, model step S107). The bracketed source tags are for checking and will be removed from the journal text:

- [M] is the model file `scripts/model_development/codegen/models/run3/run3_S107.json` in the worktree `.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/`, and [M: name] is an entry in it. [M note k] is item k of its `description`.
- "S041.S11" is sub-step S11 of derivation step S041, in `runs/model-development/full-run/20261125-201254/steps/S041_derive/<run id>/answer.json`.
- [B] is the task brief `workflows/model-development/goal/goal_v3.md`; [P] is `workflows/model-development/goal/parameters.json`.

Where the model file and a derivation step differ, the model file is the statement of the model, and the difference is noted.

No simulation of this model has been run. The acceptance tests are being built. Every property stated below is shown for the continuous equations, by derivation, and none has been checked against a simulation.

## 1. Physical setting and assumptions

The sample is a packing of rigid basalt grains, 5 to 100 $\mu$m across, whose pore space holds air at 1 atm, water ice and water vapor [B §2]. There is no liquid water. The temperature lies between $-80$ and $0\,^\circ$C, and within one sample it varies by at most about 1 K [B §2; P conditions.temperature]. The grains do not move, are impermeable to vapor, and conduct and store heat [B §2]. The grain geometry is given as a gridded field $P_m$ (the pore mask), equal to 1 in the pore space and 0 in a grain [B §2, §7].

We make the following assumptions (S038, assumptions A1 to A5).

- The pore air is at rest and at uniform pressure $p_a = 101325$ Pa. Vapor moves by molecular diffusion only. Stefan flow is left out; its relative size is at most 0.6 % (at $0\,^\circ$C) (S038, neglected effects).
- Vapor and air are ideal gases.
- Energy is measured from ice at the run temperature $T_0$. The latent heat, specific heats and conductivities are constant. The volumetric heat capacity of the pore air, $C_g$, is evaluated once at $T_0$. The heat capacity of the vapor is left out; it is at most about 0.4 % of $C_g$ (S038, neglected effects).
- Temperature is continuous across every interface. The surface energy is not stored in the energy balance; relative to the latent heat it is about $8\times10^{-4}$ at a curvature of $2\times10^{7}$ m$^{-1}$ (S038, neglected effects).
- The ice is hexagonal. Near $-80\,^\circ$C, cubic ice would have a vapor pressure 3 to 11 % higher (S038, neglected effects); this is a choice of scope.

## 2. The sharp-interface problem

The model is built to reproduce the following free-boundary problem (S038.S11). Here $\rho_v$ is the vapor mass density in the gas (kg m$^{-3}$), $T$ the temperature in kelvin, $v_n$ the normal velocity of the ice surface (positive for growth), $\mathbf n$ its unit normal pointing from ice into gas, $\chi=\nabla\cdot\mathbf n$ its curvature (positive where the ice is convex; the sum of the principal curvatures in 3D), and $\mathbf m$ the unit normal of a grain surface pointing into the pore (S038.S8, S038 symbols).

In the gas, ice and grains:
$$
\partial_t\rho_v+\nabla\cdot\mathbf j_v=0,\qquad \mathbf j_v=-\frac{D_v(T)}{T}\nabla(\rho_vT),
$$
$$
C_g\,\partial_tT=\nabla\cdot(k_a\nabla T)\ \text{(gas)},\qquad \rho_ic_i\,\partial_tT=\nabla\cdot(k_i\nabla T)\ \text{(ice)},\qquad \rho_rc_r\,\partial_tT=\nabla\cdot(k_r\nabla T)\ \text{(grain)}.
$$
The flux $\mathbf j_v$ is Fick's law in the vapor mole fraction, rewritten at uniform pressure (S038.S1). Its $\nabla T/T$ part changes a thermally driven flux by 3.3 % at $-80\,^\circ$C and 4.7 % at $0\,^\circ$C, so it is kept (S038.S2). The gas heat equation is the gas energy balance minus $L_{sub}$ times the vapor balance (S038.S4). $D_v$ is the vapor diffusivity, $k$ the conductivities, $c$ the specific heats and $\rho_i$, $\rho_r$ the densities of ice and grain (Section 7).

On the ice surface (S038.S5 to S038.S7):
$$
\rho_v=\rho_{vs}(T)\,(1+d_0\chi)+\rho_i\beta_{sub}v_n,\qquad (\rho_i-\rho_v)\,v_n+\mathbf j_v\cdot\mathbf n=0,
$$
$$
\rho_iL_{sub}v_n=k_i\partial_nT_i-k_a\partial_nT_g+(\rho_ic_i-C_g)(T-T_0)\,v_n .
$$
The first is the Hertz-Knudsen law with the saturation density adjusted for curvature [B §3.1, §3.3]. $\rho_{vs}(T)$ is the saturation vapor density over flat ice, $d_0=\gamma_{iv}m_w/(\rho_ik_BT)$ the capillary length and $\beta_{sub}=\sqrt{2\pi m_w/(k_BT)}/\alpha_c$ the kinetic coefficient, all at the local temperature; $\gamma_{iv}$ is the ice-vapor surface energy, $m_w$ the mass of a water molecule, $k_B$ the Boltzmann constant and $\alpha_c$ the condensation coefficient [P interface_relations]. The second is the jump of the water balance. The third is the jump of the energy balance; its last term keeps the total energy exactly conserved when the heat capacities of ice and air differ (S038.S7). $L_{sub}$ is the latent heat of sublimation, and $\partial_nT_i$, $\partial_nT_g$ are the normal derivatives on the ice and gas sides.

On grain surfaces, $\mathbf j_v\cdot\mathbf m=0$, and temperature and heat flux are continuous. Where the ice surface meets a grain, Young's law fixes the contact angle $\theta$, measured through the ice (S038.S9):
$$
\gamma_{iv}\,\mathbf n\cdot\mathbf m=\gamma_{rv}-\gamma_{ri}\quad\Longleftrightarrow\quad \mathbf n\cdot\mathbf m=\cos\theta ,
$$
with $\gamma_{rv}$ and $\gamma_{ri}$ the grain-vapor and grain-ice surface energies.

Two physical lengths set the scales. The capillary length $d_0$ is 1.331 nm at 193 K and 0.941 nm at 273 K. The kinetic length $\ell_k=\beta_{sub}D_v$ is about 0.1 to 0.15 $\mu$m at $\alpha_c=1$ and 1.0 to 1.5 mm at $\alpha_c=10^{-4}$ (S038.S14). Over a 10 $\mu$m pore, vapor diffusion and heat conduction relax in microseconds to a fraction of a millisecond, while the ice changes over seconds to hours (S038.S15). The model keeps every storage term; it does not use a quasi-static approximation.

## 3. Diffuse-interface formulation

The model has four unknown fields [M: fields]:

- $\psi_s$, a smoothed pore indicator (dimensionless), from which the grain geometry is built (Section 4);
- $\phi$, the ice phase field: 1 in ice, 0 in gas, and 0 in grains;
- $\rho_v$, the vapor density per unit gas volume (kg m$^{-3}$);
- $T$, the temperature in kelvin, continuous through ice, gas and grains. The model file calls it `T_K`; the output temperature is $T-273.15$ K in degrees C [M: to_contract].

Three derived quantities from Section 4 appear below: the wall indicator $\psi$ (1 in the pore, 0 in a grain, smooth across a wall), the storage weight $w=\delta_w+(1-\delta_w)\psi$, and the floored norm $|\nabla\psi|_n$. Without grains, $\psi=w=1$.

**Phase-field equation.** The ice phase field obeys [M: equations.phi; S078.S12]
$$
w\,\tau_\phi\big(\partial_t\phi+G_{lim}\big)-\nabla\cdot\big(\psi W^2\nabla\phi\big)+\psi f'(\phi)-\psi\lambda_c\,g'(\phi)\,U-\sqrt2\,W\cos\theta\,\phi(1-\phi)\,|\nabla\psi|_n=0 .
$$
$W$ is the width of the diffuse ice-gas interface, a numerical length (Section 6). The double-well derivative is $f'(\phi)=2\phi(1-\phi)(1-2\phi)$, from $f=\phi^2(1-\phi)^2$, and the tilting derivative is $g'(\phi)=30\phi^2(1-\phi)^2$ [M: f_dw, g_tl; S039.S1]. The driving force is the supersaturation $U=\rho_v/\rho_{vs}(T)-1$, evaluated at the local temperature [M: U_s]. The coupling constant $\lambda_c$ and the relaxation time $\tau_\phi$ come from the thin-interface analysis (Section 5). The last term is the wetting term (Section 4). $G_{lim}$ is a growth limiter that keeps $\rho_v$ non-negative (below). The 1D equilibrium profile is $\phi_0=\tfrac12\big[1-\tanh\big(r/(\sqrt2W)\big)\big]$, with $r$ the signed distance from the $\phi=1/2$ surface, positive into the gas (S041.S3). Between $\phi=0.015$ and $0.985$ it spans $5.918\,W$ (S048.S2).

**Water balance.** The stored water per unit volume is $m_t=w(\rho_i\phi+a_g\rho_v)$, and it obeys [M: equations.rho_v; S078.S3]
$$
\partial_t\big[w(\rho_i\phi+a_g\rho_v)\big]+\nabla\cdot(\psi\mathbf J)=0,\qquad \mathbf J=-\frac{D_v(T)}{T}\,\mathsf M\,\nabla(\rho_vT),\qquad \mathsf M=a_g\mathbf I+(1-a_g)\frac{\nabla\phi\otimes\nabla\phi}{|\nabla\phi|^2+\delta_a^2/W^2}.
$$
The gas factor $a_g=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ is the gas fraction $1-\phi$, clamped to $[0,1]$ and floored at $\delta_a=10^{-5}$ so that the vapor storage never vanishes in ice (S071.S1, S071.S5). The mobility tensor $\mathsf M$ raises the vapor diffusivity from $a_gD_v$ toward $D_v$ along the interface normal only; its eigenvalues lie in $[a_g,1]$ (S078.S1). It takes the place of an anti-trapping current (Section 5). The model file writes $\mathbf J$ in components through the projected gradient $G_n=\nabla\phi\cdot\nabla(\rho_vT)/(|\nabla\phi|^2+\delta_a^2/W^2)$ [M: G_n, J_x]. The physical water flux is $\psi\mathbf J$, so no water crosses a grain.

**Energy balance.** The stored energy per unit volume, measured from ice at $T_0$, is $e_t=C(T-T_0)+L_{sub}\,w\,a_g\rho_v$, and it obeys [M: equations.T_K; S078.S3]
$$
\partial_t\big[C(T-T_0)+L_{sub}\,w\,a_g\rho_v\big]+\nabla\cdot\big(-k\nabla T+L_{sub}\,\psi\mathbf J\big)=0,
$$
$$
C=w\phi\,\rho_ic_i+w(1-\phi)\,C_g+(1-w)\,\rho_rc_r,\qquad k=w\phi\,k_i+w(1-\phi)\,k_a+(1-w)\,k_r .
$$
All water moves as vapor, so the energy flux carries $L_{sub}$ times the water flux. Subtracting $L_{sub}$ times the water balance leaves conduction with the latent source $L_{sub}\rho_i\partial_t(w\phi)$ (S078.S3). Heat capacity and conductivity are linear in the local fractions of ice, gas and grain (S043.S3, S042.S12).

**Time derivatives in the model file.** The model file writes each storage term as its chain-rule expansion in the fields and their time derivatives (S091.S4 to S091.S6) [M: dm_dt, de_dt]. It takes the derivative of the clamp in $a_g$ as $H_g=1$, which is exact for $\phi\in[0,1]$; on the kinks $\phi\in\{0,1\}$, $\partial_t\phi=0$ almost everywhere, so the value there does not affect conservation (S091.S3, S091.S7) [M note 4].

**Growth limiter.** Ice growth is a vapor sink, so growth must stop when the vapor is nearly exhausted. The limiter is [M: G_lim; S039.S3; S078.S10]
$$
G_{lim}=\max\Big(0,\ \frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\rho_{fl})}-1\Big)\max(\partial_t\phi,0),\qquad \rho_{fl}=\epsilon_\rho\rho_{vs},\qquad \epsilon_\rho=\frac{d_0(T_0)}{n_\rho R_{ref}} .
$$
It slows growth, never sublimation, and only where $\rho_v<\epsilon_v\rho_{vs}$, with $\epsilon_v=10^{-3}$ (S039.S3). The floor $\rho_{fl}$ keeps it finite at $\rho_v=0$; $\epsilon_\rho$ is the vapor accuracy target, 1 % of the Gibbs-Thomson shift $d_0/R_{ref}$ of the largest resolved ice radius $R_{ref}=24\,\mu$m ($n_\rho=100$) (S071.S9, S087.S4). The limiter is the agent's construction; no checked claim supports it (S039.S3).

**Properties of the continuous equations.**

- Water and energy are conserved exactly: both balances are divergence laws, so their integrals change only by boundary fluxes, which vanish on closed boundaries and cancel on periodic ones (S043.S8, S078.S3, S091.S8). This holds for any choice of $\tau_\phi$, $\lambda_c$, limiter and wetting term, because these enter only the phase-field equation (S050.S6).
- $0\le\phi\le1$ for $0\le\phi(t{=}0)\le1$, by a maximum-principle argument; $f'$, $g'$ and the wetting term all vanish at $\phi=0$ and 1 (S039.S8, S043.S9).
- Without the floor $\rho_{fl}$, $\rho_v\ge0$ follows from a first-touch argument, because $\mathsf M$ is positive semidefinite (S078.S8). With the floor, positivity is approximate: below $\rho_{fl}$, growth continues at up to $\epsilon_\rho/\epsilon_v\le5.5\times10^{-4}$ of its unlimited rate, and the estimated undershoot is at most $9.6\times10^{-6}\rho_{vs}$ (at $\alpha_c=1$, 193 K). This is an estimate (S078.S11). It is 17 times the accuracy target $\epsilon_\rho$ (S087.S5).

## 4. Grains

**Pore indicator.** The pore mask $P_m$ is a 0/1 field on the mesh nodes. It is smoothed by a screened Poisson equation with the smoothing length $\ell_s$ (S049.S7, S050.S1) [M: equations.psi_s]:
$$
\psi_s-\nabla\cdot\big(\ell_s^2\nabla\psi_s\big)=P_m,\qquad \ell_s^2\,\partial_\nu\psi_s=0\ \text{or periodic on}\ \partial\Omega .
$$
By the maximum principle $0\le\psi_s\le1$, and $\int_\Omega\psi_s\,dV=\int_\Omega P_m\,dV$ (S043.S2). The data do not depend on time, so $\psi_s$ is the same at every time (S091.S1).

**Sharpening.** The indicator used in the equations is a pointwise, monotone sharpening of $\psi_s$ with the exponent $m=\ell_s/\xi_g$ [M: S_sh, m_sh; S049.S7]:
$$
\psi=S_m(\psi_s)=\begin{cases}\tfrac12(2\psi_s)^m, & 0\le\psi_s\le\tfrac12,\\[2pt] 1-\tfrac12(2-2\psi_s)^m, & \tfrac12\le\psi_s\le1 .\end{cases}
$$
The model file writes this as one product of clamped terms [M: S_sh]. On a flat wall, with $d$ the signed distance from the wall (positive into the pore), $\psi=\tfrac12e^{d/\xi_g}$ for $d<0$ and $1-\tfrac12e^{-d/\xi_g}$ for $d>0$ (S049.S7). The smoothing length $\ell_s$ filters the voxel staircase of the mask, and $\xi_g$ sets the width of the wall. Level sets and gradient directions of $\psi_s$ are kept, and no field is added (S049.S7).

**How the grains enter.** The indicator $\psi$ weights every gradient term, so no water flux and no phase-field flux cross a grain, and the double-well and coupling terms switch off in grains. The storage weight $w=\delta_w+(1-\delta_w)\psi$, with $\delta_w=10^{-6}$, keeps the time-derivative terms from vanishing in grains (S043.S3). Heat is conducted and stored in grains through $C$ and $k$. With no grains ($P_m\equiv1$), the equations reduce to the grain-free ones term for term (S043.S7). Deep in a grain the rate factor $\psi/w$ goes to zero, so $\phi$ stays at its initial value 0 and ice does not enter grains; the ice held in a wall layer is at most $\xi_g/2+\delta_wb_g$ per unit wall area, with $b_g$ the grain thickness (S043.S12, S047.S9).

**Wetting.** The wetting term comes from adding a wall energy to the phase-field free energy (S046.S1 to S046.S3):
$$
\mathcal F=H\!\int_\Omega\Big[\psi\Big(\tfrac{W^2}{2}|\nabla\phi|^2+f(\phi)\Big)+|\nabla\psi|\,f_w(\phi)\Big]dV,\qquad f_w=-\sqrt2\,W\cos\theta\Big(\frac{\phi^2}{2}-\frac{\phi^3}{3}\Big),\qquad H=\frac{3\sqrt2\,\gamma_{iv}}{W}.
$$
$H$ scales the functional so that its ice-gas surface energy, $\sqrt2W/6$ in reduced units, equals $\gamma_{iv}$. Then $H[f_w(1)-f_w(0)]=-\gamma_{iv}\cos\theta=\gamma_{ri}-\gamma_{rv}$, which is Young's law. The variation of the wall term is $-\sqrt2\,W\cos\theta\,\phi(1-\phi)|\nabla\psi|$, the last term of the phase-field equation. The results are:

- On a flat wall, the tilted planar profile whose normal satisfies $\mathbf n\cdot\mathbf m=\cos\theta$ solves the stationary equation exactly, for any $W$ and $\xi_g$ (S046.S5; rechecked with the sharpened $\psi$ in S050.S9).
- Near a wall, a weighted gradient term alone adds a spurious curvature $\partial_n\ln\psi$ to the Gibbs-Thomson condition (S043.S10). The wetting term replaces it by a term that vanishes where the ice meets the wall at $\theta$ (S046.S6). A film parallel to the wall still feels a shift up to $(1-\cos\theta)\,d_0/\xi_g$ (S046, neglected effects); $d_0(193\,\mathrm K)/\xi_g=0.89$ % at $\xi_g=0.15\,\mu$m (S087.S12).
- As $W\to0$ the recovered angle equals $\theta$ (S046.S9). At finite $W$ the leading error is $\cos\theta_{rec}-\cos\theta=-\tfrac{\ln2}{2}\big(\tfrac{\pi^2}{6}-1\big)\cos^2\theta\,W^2\chi_c/\xi_g$, with $\chi_c$ the ice curvature at the contact line; it vanishes at $90^\circ$ (S046.S10).
- At $U=0$ a flat gas gap between ice and a grain cannot be stationary at any angle, so no gas layer forms where ice meets a grain (S047.S3; rechecked in S050.S8).

The model file floors $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$ as $|\nabla\psi|_n=\sqrt{S_m'^2|\nabla\psi_s|^2+\delta_a^2/W^2}$, because $|\nabla\psi|$ cannot be differentiated where $\nabla\psi=0$ (S087.S9, S087.S10) [M: gpsi_n, F_wet]. In the pore interior the floor acts as a supersaturation shift $|\cos\theta|\,\delta_ad_0/W$, at most 0.16 of $\epsilon_\rho$ (S087.S10). The wetting results above have not been checked by a simulation.

**Known limits of the grain treatment.**

- A grain of thickness $b$ leaks vapor; the leak relative to a gas gap of the same thickness is $\frac{x}{m}\,2^{m-1}e^{-x/2}/B_m$, with $x=b/\xi_g$ and $B_m=\sqrt\pi\,\Gamma(m/2)/\Gamma((m+1)/2)$ (S049.S9). It stays below 1 % for $b\ge x_{leak}\xi_g$, with $x_{leak}=15.614$ at $m=4.0825$, that is $b\ge2.34\,\mu$m (S091.S15).
- Smoothing moves a curved wall toward the grain center by about $\ell_s^2\kappa_g/2$, with $\kappa_g$ the grain curvature (S049.S8). The exact disc solution gives about 12 % more (S087, neglected effects).
- Each grain-air wall adds a heat resistance, with coefficient $m_{ra}=\ln\frac{k_r+k_a}{2k_a}-\frac{k_a}{k_r}\ln\frac{2k_r}{k_r+k_a}=3.75318304$ (S091.S13). For a gas layer of thickness $\ell_T$ between two grains, the relative heat-flux error is $2m_{ra}\xi_g/\ell_T$ (S048.S5), 4.5 % at $\ell_T=25\,\mu$m (S087.S12).
- With a 0/1 mask, the voxel staircase tilts a wall that is nearly aligned with the mesh by about $11^\circ$ at $\ell_s=4.08h$. An area-fraction mask keeps the tilt below $2^\circ$ (S049.S6, S087, neglected effects). The brief supplies a 0/1 mask [B §2].

## 5. Coupling constants from the thin-interface analysis

The constants follow from an asymptotic analysis of the grain-free equations to first order in $W\chi$ and $Wv_n/D_v$, of the one-sided type used for alloy solidification (S041; the step cites Karma 2001 and Echebarria et al. 2004 through its checked claims). The vapor field is written as the deficit $u=(\rho_{vs}-\rho_v)/(\rho_i-\rho_{vs})$, which puts the water balance in the form of the one-sided alloy model with partition coefficient 0 (S041.S1, S041.S2).

**Coupling constant.** Matching the curvature term of the recovered interface condition to $\rho_{vs}d_0\chi$ gives (S041.S11) [M: lam_c]
$$
\lambda_c=\frac{\sqrt2\,W}{6\,d_0(T)} .
$$
The factor $\sqrt2/6=I_W=\int(\mathrm d\phi_0/\mathrm d\eta)^2\,\mathrm d\eta$ is the reduced surface energy (S041.S8). The 30 in $g'$ makes $g$ rise by exactly 1 from gas to ice, since $\int_0^1p^2(1-p)^2\,\mathrm dp=1/30$ (S087.S2). Because $\rho_{vs}$ and $d_0$ are evaluated at the local $T$, the Gibbs-Thomson condition is recovered at the local temperature [B §4.1]. At $-40\,^\circ$C and $W=0.15\,\mu$m, $\lambda_c=32.08$ (S107.S2).

**Relaxation time.** Matching the velocity terms to $\rho_i\beta_{sub}v_n$ gives (S041.S12, with $a_e$ from S078.S6) [M: tau_S041]
$$
\tau_\phi^{(0)}=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\qquad a_e=a_k-\frac{\pi}{4}\delta_a,\qquad a_k=\hat F-\hat K=0.5539003 .
$$
Here $\hat F=\int_0^\infty\phi_0\,\mathrm d\eta=\tfrac{\sqrt2}{2}\ln2=0.4901291$ is the extrapolation integral and $\hat K=-\int g'(\phi_0)\,\phi_0'\,G\,\mathrm d\eta=-0.0637712$ the solvability integral, with $G(\eta)=-\int_0^\eta(1-\phi_0)$ (S041.S7 to S041.S9). The main session recomputed $\hat F$, $\hat K$, $a_k$ and $I_W$ by independent quadrature and obtained the same values. Both terms of $\tau_\phi^{(0)}$ are positive, so the surface kinetics are recovered for every $\alpha_c\in[10^{-4},1]$ without a vanishing-kinetics limit (S041.S12). Using $\rho_{vs}$ in place of the interface vapor density in the second term leaves a kinetic error of at most $3\times10^{-6}$ of $\beta_{sub}$ at $W=0.15\,\mu$m (S087, neglected effects).

**Anti-trapping replaced by a normal mobility.** S041 derived an anti-trapping current with coefficient $a_{at}=1/\sqrt2$ in the $\phi\in[0,1]$ normalization (S041.S6). That current needs $\partial_t\phi$ in the flux, which the model format does not allow without an extra field (S078.S1). S078 replaced it by the mobility $\mathsf M$ of Section 3. On the inner profile, $\mathsf M$ gives the normal diffusivity factor $q_e(\phi_0)=a_g+(1-a_g)\,2\phi_0^2(1-\phi_0)^2/\big(2\phi_0^2(1-\phi_0)^2+\delta_a^2\big)$, which equals 1 inside the interface as $\delta_a\to0$; it then reproduces the inner vapor profile that the anti-trapping current was built to give (S078.S4, S078.S5). Only $\hat F$ changes, by $(\pi/4)\delta_a$, so $a_e=0.5538925$ (S078.S6). Without the enhancement the ice-side vapor integral would be 8.14 in place of 0.49 (S078.S6). The model file contains no anti-trapping current. The mobility is the agent's construction (S078, questions).

**Nonlinear coupling.** The analysis above assumes $\lambda_c|U|\ll1$. For a flat surface limited by kinetics, the planar travelling wave is exact: with $c=\tau_\phi v_n/W$ and tilt $s=\lambda_cU$, $c\,I(s)=s$, where $I(s)=\int\Phi'^2\,\mathrm d\eta$ is even in $s$ (S049.S2). With $\tau_\phi^{(0)}$ the speed error is about $-2s^2$ (S049.S3). Dividing by the fitted ratio $Q=I/I_W$ restores the linear Hertz-Knudsen law (S049.S5) [M: tau_phi, Q_s, s_bar]:
$$
\tau_\phi=\frac{\tau_\phi^{(0)}}{Q(\bar s)},\qquad \bar s=\min\big(\max(\lambda_cU,-s_{cap}),s_{cap}\big),\qquad Q(s)=1+1.9582s^2-7.5986s^4+24.7965s^6-34.8477s^8,
$$
with $s_{cap}=0.5$. The fit is within $3.8\times10^{-4}$ of $Q$ on $|s|\le0.5$, and $Q\ge1$ there, so $\tau_\phi>0$ (S087.S3, S050.S2). The largest tilt in the expected test conditions is 0.213, inside the fitted range (S087.S13).

**Errors left in the model.**

- The stretching and surface-diffusion excesses of the mass balance vanish by the symmetry of $\phi_0$, so the Stefan condition has no $O(W)$ correction (S041.S14, S078.S7). The heat balance has none either (S042.S6).
- Linear interpolation of a conductivity ratio $k_i/k_a=114.5$ gives a temperature jump $W J_k(\partial_nT_i-\partial_nT_g)$ across the interface, with $J_k=\ln(k_i/k_a)/\sqrt2=3.352$ (S042.S9). For a gas layer of thickness $\ell_T$ between two ice surfaces, the relative heat-flux error is $2J_k(1-k_a/k_i)W/\ell_T$ (S048.S4), 4.0 % at $\ell_T=25\,\mu$m (S087.S12).
- The phase field reads $\rho_{vs}$ at a temperature offset from the gas-side temperature by $W(G_g\partial_nT_g+G_i\partial_nT_i)$, with $G_g=-G_i=3.36120802$ (S042.S11, S091.S12). In a temperature gradient held in the gas this gives a relative error $2G_gW/\ell_T$ in the temperature difference that drives vapor between two ice surfaces (S048.S4).
- No checked claim gave a jump-free conductivity interpolation, so these errors are bounded through $W$ (Section 6) and not removed (S042.S12).
- The coefficients of the second-order terms in $W\chi$ are taken as 1 in the bounds; S041 gives only their scaling (S048, neglected effects).

These constants and error estimates have not yet been compared with simulations; the curvature and kinetics acceptance tests are meant to measure them.

## 6. Numerical lengths, their bounds and the mesh rule

The model has three numerical lengths: the ice-gas interface width $W$, the wall width $\xi_g$ and the smoothing length $\ell_s$. Each is declared with its derived bounds, its value rule and its mesh rule, "at least one element per length" [M: params W, xi_g, ell_s]. The mesh spacing $h$ is the smallest value over the three lengths of (value)/(elements per length) [M note 5].

| Length | Lower bounds | Upper bounds | Value | Source |
|---|---|---|---|---|
| $W$ | $h$ | $\sqrt{\epsilon_\chi}R_{min}$; $\dfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)}$; $\dfrac{\epsilon_q\ell_T}{2G_g}$; $\dfrac{6s_{cap}d_0(T_{hi})}{\sqrt2\,U_{i,max}}$ | $h=0.15\,\mu$m, in $[0.150,0.186]\,\mu$m | S048.S3, S048.S4, S087.S13, S107.S3 |
| $\xi_g$ | $h$; $\dfrac{(\pi^2-6)\ln2}{12}\dfrac{\cos^2\theta\,W^2\chi_c}{\epsilon_\theta\sin\theta}$ | $\dfrac{\epsilon_q\ell_T}{2m_{ra}}$; $\dfrac{b_{min}}{x_{leak}}$ | $h=0.15\,\mu$m, in $[0.150,0.1665]\,\mu$m | S046.S10, S048.S5, S087.S8, S091.S15, S107.S3 |
| $\ell_s$ | $h$; $\xi_g$ (so that $m\ge1$) | $\sqrt{hR_{g,min}}$; $\ell_{st}=1.598\,\mu$m; $\ell_{sl}=2.508\,\mu$m | $\sqrt{hR_{g,min}}=0.6124\,\mu$m | S049.S8, S087.S9, S087.S15, S091.S15, S091.S16 |

The bounds say what each length controls.

- **$W$.** The curvature bound keeps $(W\chi)^2\le\epsilon_\chi=0.04$ for ice radii $\ge R_{min}=2.5\,\mu$m. The two heat bounds keep the relative heat-flux error and the temperature-offset error of Section 5 below $\epsilon_q=0.05$ for gas layers $\ge\ell_T=25\,\mu$m. The coupling bound keeps $|\lambda_cU|\le s_{cap}$ at $0\,^\circ$C, where $d_0$ is smallest, for interface supersaturations up to $U_{i,max}=0.008$ (S048.S3, S048.S4, S049.S5). At $W=0.15\,\mu$m the temperature-offset bound is the tightest: it needs $\ell_T\ge20.2\,\mu$m, against $19.9\,\mu$m for the heat-flux bound (S087.S13).
- **$\xi_g$.** The lower bound keeps the contact-angle error below $\epsilon_\theta=2^\circ$ at the contact-line curvature $\chi_c=2\times10^5$ m$^{-1}$; it is $0.0744\,\mu$m at $20^\circ$, below $h$ (S087.S12). The upper bounds limit the grain-wall heat error to $\epsilon_q$ and the leak through grains of thickness $\ge b_{min}=5\,\mu$m to 1 %. The heat bound is the tighter one: $0.1665\,\mu$m against $0.320\,\mu$m (S107.S3, S091.S15).
- **$\ell_s$.** The value is the largest $\ell_s$ for which the wall shift $\ell_s^2\kappa_{g,max}/2$ stays below $\delta_g=h/2$, with $\kappa_{g,max}=1/R_{g,min}$ and $R_{g,min}=2.5\,\mu$m (S049.S9, S087.S8, S091.S10). The largest $\ell_s$ is chosen because it reduces the staircase tilt most (S049.S9). The thin-feature bound $\ell_{st}$ comes from the wall shift in a slab of thickness $b_{min}$ (S091.S16), and $\ell_{sl}$ from the leak law, which needs $m\le16.72$ (S091.S15). None of the $\ell_s$ bounds depends on $T$, $\alpha_c$ or $\theta$ (S087.S15). The sharpening exponent is $m=\ell_s/\xi_g=4.0825$ (S087.S8).

**Mesh rule.** With one element per length, the $\phi$ profile spans 5.9 elements and the $\psi$ profile 7.0 elements between the 1.5 % and 98.5 % levels (S048.S2, S087.S8). On the $90\times48\,\mu$m test sample this gives $600\times320$ square elements of $h=0.15\,\mu$m [M: h_m; S085.S2].

**Bounds left out.** Three lower bounds on test geometry are left out of the $\xi_g$ resolution entry as test-geometry minimums [M note 3; M: xi_g]. At $\xi_g=h$ they require grain radii $\ge3.0\,\mu$m (curvature, $\xi_g\kappa_{g,max}\le0.05$), contact lengths $\ge7.35\,\mu$m (the angle-error trend taken from Yu et al. through S048) and contact lengths $\ge6.27\,\mu$m (the gas foot under the ice at $20^\circ$) (S087.S12, S087.S14). The first is not met by the smallest grains of the brief, 5 $\mu$m across (radius 2.5 $\mu$m) [B §2].

**Regularization constants.** Each has an admissible range derived at $W=0.15\,\mu$m, and the value lies inside it (S087.S4 to S087.S7):

| Constant | Role | Value | Admissible range | Source |
|---|---|---|---|---|
| $\delta_w$ | storage-weight floor | $10^{-6}$ | $[2.2\times10^{-11},\,10^{-5}]$ | S043.S3, S087.S6 |
| $\delta_a$ | gas-factor floor; projector regularization | $10^{-5}$ | $[3.3\times10^{-7},\,2.03\times10^{-5}]$ | S071.S1, S087.S7 |
| $\epsilon_v$ | limiter threshold | $10^{-3}$ | $(5.5\times10^{-7},\,0.998)$ | S039.S3, S087.S5 |
| $n_\rho$ | accuracy target, $\epsilon_\rho=d_0(T_0)/(n_\rho R_{ref})$ | 100 | $[100,\,167]$ | S071.S9, S087.S4 |

The floor $\delta_a$ lets vapor diffuse through ice at $\delta_aD_v$. A 10 $\mu$m ice slab then conducts $4.9\times10^{-3}$ of a gas gap of the same thickness; ice thinner than $6.8\,\mu$m ($\alpha_c=10^{-4}$) or $4.0\,\mu$m ($\alpha_c=10^{-3}$) leaks more than 1 % (S078.S9, S087.S7).

## 7. Material laws and parameter values

The laws below are evaluated at the local temperature $T$ in kelvin, except $C_g$ and $\epsilon_\rho$, which are evaluated at the run temperature $T_0$ [M: functions].
$$
P_{vs}(T)=(1\,\mathrm{Pa})\exp\Big(\frac{k_{p0}}{T}+k_{p1}+k_{p2}T+k_{p3}T^2+k_{p4}T^3+k_{p5}\ln\frac{T}{1\,\mathrm K}\Big),\qquad \rho_{vs}=\frac{m_wP_{vs}}{k_BT},
$$
$$
D_v(T)=D_{v0}\Big(\frac{T}{T_{v0}}\Big)^{n_v},\qquad C_g=\frac{p_aM_ac_a}{k_BN_AT_0} .
$$
$P_{vs}$ is the saturation vapor pressure over flat ice, Eq. 8 of Moure and Fu (2024) with the coefficients of their SI Table S2; $D_v$ is their Eq. 15. The user selected both laws [P user_selected_laws]. $D_v$ applies at 1 atm. $C_g$ is the ideal-gas air density at $p_a$ and $T_0$ times $c_a$ (S091.S11). At $-40\,^\circ$C these give $\rho_{vs}=1.195\times10^{-4}$ kg m$^{-3}$, $D_v=1.635\times10^{-5}$ m$^2$ s$^{-1}$, $d_0=1.102\times10^{-9}$ m and $C_g=1581$ J m$^{-3}$ K$^{-1}$ (S107.S2).

| Symbol | Meaning | Value | Units | Source |
|---|---|---|---|---|
| $\rho_i$ | ice density | 919 | kg m$^{-3}$ | [P] |
| $k_i$ | ice conductivity | 2.29 | W m$^{-1}$ K$^{-1}$ | [P] |
| $c_i$ | ice specific heat | 1960 | J kg$^{-1}$ K$^{-1}$ | [P] |
| $k_a$ | air conductivity | 0.02 | W m$^{-1}$ K$^{-1}$ | [P] |
| $c_a$ | air specific heat at constant pressure | 1044 | J kg$^{-1}$ K$^{-1}$ | [P]; flagged there, dry air is about 1004 |
| $M_a$ | molar mass of dry air | 0.0289644 | kg mol$^{-1}$ | [P]; U.S. Standard Atmosphere 1976, to be checked |
| $p_a$ | pore gas pressure | 101325 | Pa | [P] |
| $\rho_r$ | grain density (basalt) | 2900 | kg m$^{-3}$ | [P]; handbook value, unverified |
| $k_r$ | grain conductivity (basalt) | 1.7 | W m$^{-1}$ K$^{-1}$ | [P]; handbook value, unverified |
| $c_r$ | grain specific heat (basalt) | 840 | J kg$^{-1}$ K$^{-1}$ | [P]; handbook value, unverified |
| $L_{sub}$ | latent heat of sublimation | $2.83\times10^6$ | J kg$^{-1}$ | [P] |
| $\gamma_{iv}$ | ice-vapor surface energy | 0.109 | J m$^{-2}$ | [P] |
| $m_w$ | mass of a water molecule | $2.9915\times10^{-26}$ | kg | [P] |
| $k_B$ | Boltzmann constant | $1.380649\times10^{-23}$ | J K$^{-1}$ | [P] |
| $N_A$ | Avogadro constant | $6.02214076\times10^{23}$ | mol$^{-1}$ | [P] |
| $k_{p0},\dots,k_{p5}$ | coefficients of $P_{vs}$ | $-5865$ K, 22.24, 0.01375 K$^{-1}$, $-3.403\times10^{-5}$ K$^{-2}$, $2.697\times10^{-8}$ K$^{-3}$, 0.6918 | as listed | [P] |
| $D_{v0}$, $T_{v0}$, $n_v$ | diffusivity law | $2.178\times10^{-5}$ m$^2$ s$^{-1}$, 273.15 K, 1.81 | as listed | [P] |
| $T_0$ | run temperature | $-80$ to $0\,^\circ$C | K in the equations | run condition [M: temp0] |
| $\alpha_c$ | condensation coefficient | $10^{-4}$ to 1 | 1 | run condition [P] |
| $\theta$ | Young contact angle | $20^\circ$ to $160^\circ$ | rad in the equations | run condition [P] |

Derived constants of the model: $a_k=0.5539003$ (S041.S9, S087.S1); $c_g=30$ (S087.S2); $s_{cap}=0.5$ and $q_2,\dots,q_8$ as in Section 5 (S049.S5, S087.S3); $J_k=3.352$ (S042.S9); $G_g=3.36120802$ (S091.S12); $m_{ra}=3.75318304$ (S091.S13); $x_{leak}=15.614$ (S091.S15). The test lengths in the bounds are $R_{min}=2.5\,\mu$m, $\ell_T=25\,\mu$m, $b_{min}=5\,\mu$m, $R_{g,min}=2.5\,\mu$m, $\chi_c=2\times10^5$ m$^{-1}$ and $U_{i,max}=0.008$; the tolerances are $\epsilon_\chi=0.04$, $\epsilon_q=0.05$, $\epsilon_\theta=2^\circ$ and $R_{ref}=24\,\mu$m [M: params, sources S087 and S091].

## 8. Numerical method

**Discretization.** The equations are solved with finite elements in PetIGA, on a fixed, structured spline mesh, with implicit time stepping [B §5]. The mesh budget assumes splines of degree 2: four fields on $600\times320$ elements give $4\times602\times322=775{,}376$ unknowns, within the limit of 8 processes with 100,000 unknowns each [B §4.10; S085.S2, S087.S8]. This budget is for the 2D test sample; in 3D the same budget gives a much coarser mesh (S048, neglected effects). Each equation has the form $F_0-\nabla\cdot F_1=0$, with $F_0$ depending on the fields, their time derivatives and gradients, and $F_1$ on the fields and gradients [B §7]. In the weak form a natural boundary condition sets the normal flux to zero. A closed boundary is natural on all fields and acts on the ice as a $90^\circ$ wall; a held temperature or held vapor density is a Dirichlet condition on that field; $\psi_s$ is natural or periodic on every boundary (S050.S11).

**Generated code.** The residual and Jacobian kernels are generated from the model file; no agent writes C [B §5.4]. The generator writes C kernels for $F_0$, $F_1$ and their exact derivatives with respect to the fields, their time derivatives and their gradients, using symbolic differentiation and common-subexpression elimination (`scripts/model_development/codegen/codegen.py`:2-9). The model uses $\min$ and $\max$ in the limiter, the clamps and the tilt clip; their derivatives are taken piecewise (S078, questions; `codegen.py`:241). The generated code passed the solver's Jacobian self-test at a finite-difference step of $10^{-6}$, with a worst relative difference of $1.7\times10^{-7}$. This test checks the derivatives of the generated code; it says nothing about the physics.

**Time scales.** $\tau_\phi$ spans about 0.06 s to $2.6\times10^{6}$ s over the ranges of $T$ and $\alpha_c$ at $W=0.165\,\mu$m, so time is not scaled by $\tau_\phi$ (S048.S11).

**Initial state and output.** The output contract gives the ice fraction $S_m(\psi_s)\,\phi_c$, the gas fraction $S_m(\psi_s)(1-\phi_c)$, the temperature in degrees C and $\rho_v$, with $\phi_c=\min(\max(\phi,0),1)$ [M: to_contract]. The back map sets $\phi$ from the ice and gas fractions and $\psi_s=S_m^{-1}$(ice plus gas fraction); in grains $\psi_s=\phi=0$ [M: from_contract, fields]. Two consequences are stated in the model file. The stored water exceeds the output total $\rho_if_{ice}+\rho_vf_{gas}$ by at most $\delta_w\rho_i+\delta_a\rho_v$ per unit volume [M note 1]. For a 0/1 mask the back map gives $\psi_s\in\{0,1\}$, and the first solve replaces it with the solution of the smoothing equation; pore space then moves within $\xi_g$ of the walls, with zero net volume at flat walls [M note 2].

No simulation of this model has been run. The acceptance tests of the brief (conservation, curvature, kinetics, transport through grains, temperature gradient, wetting, coarsening, comparison with the laboratory's reference simulations, and mesh and time-step convergence) are being built [B §8].

## Open points

1. **Time integrator and spline degree.** The sources say "implicit time stepping" [B §5], and the budget steps assume degree-2 splines (S048.S12, S085.S1). None of the sources I read names the time integrator, the nonlinear solver or its tolerances, or confirms the degree used by the generated solver.
2. **Literature.** I did not open any paper. The attributions to Karma (2001), Echebarria et al. (2004) and Yu et al. are as recorded in the derivation steps. The attribution of $P_{vs}$ to Moure and Fu (2024), Eq. 8 with SI Table S2, and of $D_v$ to their Eq. 15 comes from the work order; [P] records only "selected and checked by the user, 2026-11-27".
3. **Laws changed after the derivation.** S038 to S078 used the Murphy-Koop vapor-pressure law and Massman's diffusivity with a pressure factor $p_M/p_{gas}$. The model file uses the [P] laws, with no pressure factor. $\rho_{vs}(193.15\,\mathrm K)$ differs by 0.08 % between the two laws (S085, neglected effects). The valid temperature range of the diffusivity law below $-20\,^\circ$C is not stated in my sources; S038 noted that Massman's fit covers about $-20$ to $100\,^\circ$C.
4. **Model file and derivations differ** (the model file is used above):
   - output fractions: S078.S13 uses $w\phi$ and $w(1-\phi)$; the model file uses $S_m(\psi_s)\phi_c$ and $S_m(\psi_s)(1-\phi_c)$, from step S103, which I did not read;
   - initial phase field: S050.S11 and S071.S15 use $\phi_0=\min(1,f_{ice,0}/w)$; the model file uses $\phi=f_{ice}/\max(f_{ice}+f_{gas},p_{fl})$, clamped;
   - wetting term: S078 uses $|\nabla\psi|$; the model file uses the floored $|\nabla\psi|_n$ of S087.S10;
   - kinetic constant: S041 uses $a_k$; the model file uses $a_e=a_k-\pi\delta_a/4$ (S078.S6);
   - S041 derived an anti-trapping current ($a_{at}=1/\sqrt2$); the model file has none (S078.S1).
5. **Agent constructions without a literature source.** These are the growth limiter (S039.S3), the sharpening of $\psi_s$ (S049.S7), the normal-enhanced mobility (S078.S1) and the $U$-dependent $\tau_\phi$ fit (S049.S5). Each was derived and checked symbolically within its step, and none has been tested in a simulation.
6. **Open questions recorded in the run.** I could not see how the foreman closed them. They are: whether to raise $\epsilon_v$ to about 0.02 so that the estimated undershoot falls below $\epsilon_\rho$ (S087.S5, S087 questions; the model keeps $10^{-3}$); the reading $R_{ref}=L_y/2$ and the margin of $n_\rho=100$ (S087 questions); and the acceptance of the two failing $\xi_g$ bounds as test-geometry minimums (the model file states this per S087.Q1, whose answer text I did not see).
7. **Smallest grains.** At $\xi_g=h$ the grain-curvature bound needs grain radii $\ge3.0\,\mu$m, while the brief's smallest grains have a 2.5 $\mu$m radius (S087.S14). $\kappa_{g,max}=1/R_{g,min}$ is the 2D value; a sphere in 3D has twice the curvature (S091, neglected effects).
8. **Pore mask.** The brief supplies a 0/1 mask, for which the staircase tilt is about $11^\circ$ at $\ell_s=4.08h$; the $2^\circ$ figure needs an area-fraction mask (S087, neglected effects). How the geometry will be supplied in the tests is not stated in my sources.
9. **Parameter provenance.** In [P], $c_a=1044$ J kg$^{-1}$ K$^{-1}$ is flagged against about 1004 for dry air, $M_a$ is marked "to be checked by the user", and the basalt values are handbook values marked unverified.
10. **Error coefficients.** The second-order thin-interface coefficients are taken as 1 in the bounds (S048, neglected effects), and the angle error at $W/\xi_g\approx1$ rests on a kernel model whose error there is unknown (S048, neglected effects). The tests are meant to measure these.
