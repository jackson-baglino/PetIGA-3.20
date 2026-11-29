# The current model and run 3's model: a comparison

Status: written 2026-11-29 from the sources listed below. No simulation of run 3's model has been run. Nothing here
validates either model beyond what the cited sources show.

**Sources and how they are cited.**
- *Current model*: the hand-written solver on `main`. Cited as `src/assembly.c:L`, `src/material_properties.c:L`,
  `src/lunar_main.c:L`, `include/NASA_types.h:L`, `docs/contact_angle/README.md:L`,
  `docs/interface_width_conventions.md:L`, `preprocess/mesh_params/tool.py:L`, `docs/model_description.md:L`
  (marked historical and partially superseded, lines 15–24) and `docs/planning/18_f2_implementation_plan.md:L`
  ("doc 18").
- *Run 3's model*: the model file
  `.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/scripts/model_development/codegen/models/run3/run3_S107.json`,
  cited as `json:L`. Where a derivation differs from it, the model file wins.
- *Run 3's derivation*: graded steps in `runs/model-development/full-run/20261125-201254/steps/`. "S047 S5" means
  step 5 of `S047_derive/*/workspace/derivation.md`. The brief is `workflows/model-development/goal/goal_v3.md`;
  "requirement 4.5" is its section 4, item 5.

## Summary

Both models share one core. Each is a phase-field model of ice and vapor in air, from the thin-interface
approach of Karma and of Kaempfer and Plapp. With the run-3 width written as $W=\sqrt2\,\varepsilon$, the
grain-free ice equations have the same form (section 3). The two models differ in five ways.

1. **Grains.** The current model has no grain field: a grain is a wall of the computational domain. Run 3 puts
   the grains inside the domain as a smoothed, sharpened indicator built from the gridded mask.
2. **Temperature dependence.** The current model evaluates the capillary length and the kinetic calibration at
   the run temperature $T_0$. Run 3 evaluates them at the local temperature.
3. **Saturation density.** Run 3 uses the ideal-gas saturation density. The current model uses a mixing-ratio
   form with a fixed air density.
4. **Vapor transport and conservation.** Run 3 has a normal-enhanced vapor mobility, an exact-conservation
   form and its own thin-interface constants.
5. **Width and mesh.** Run 3's interface is about 8 times thinner than the current model's, on a mesh 4 times finer.

On the spurious gas layer: the gas fraction in run 3 is not the remainder of two independent diffuse fields.
Ice that fills a pore up to a grain is an exact steady state. A flat gas film against a flat grain wall is
not stationary at any contact angle. All three statements follow from the equations. Whether a layer
nonetheless appears in a discrete, curved, driven case is for the planned test to show.

| Row | Current model (A) | Run 3's model (B) |
|---|---|---|
| Unknown fields | $\phi$ (ice), $T$ (°C), $\rho_v$ (`assembly.c:4-5,111-113`) | $\psi_s$ (smoothed pore indicator), $\phi$, $\rho_v$, $T_K$ (K) (`json:5-54`) |
| How grains enter | as domain walls and conforming mesh boundaries; no grain field (`contact_angle/README.md:11`; `lunar_main.c:344-346`) | gridded `pore_mask` → $\psi_s$ (screened Poisson) → $S_{sh}(\psi_s)$ (sharpened) inside the domain (`json:786-790,563-567`) |
| Ice phase-field equation | nonconserved Allen–Cahn equation with the source $\propto\phi^2(1-\phi)^2(\rho_v-\rho_{vs})$ (`assembly.c:177-181`) | weighted Allen–Cahn equation with tilt $\lambda_c g'(\phi)U$, wetting term, growth limiter (`json:791-795`) |
| Vapor equation | $(1-\phi)$-weighted Fick diffusion of $\rho_v$, exchange through $\partial_t\phi$, scaled by $\xi_v$ (`assembly.c:188-191`) | water balance $\partial_t m_t+\nabla\cdot(S_{sh}\mathbf J)=0$ with tensor mobility (`json:796-804`) |
| Energy equation | $\rho c_p\partial_tT$ form; latent heat through $\partial_t\phi$; ice and air only (`assembly.c:183-185`) | total-energy balance with grain, ice and gas properties; latent heat carried by the vapor flux (`json:805-813`) |
| Saturation vapor density | $0.62\,\rho_{air}P_{vs}/(P_{atm}-P_{vs})$, $\rho_{air}=1.341$ kg m$^{-3}$ fixed (`material_properties.c:159-180`) | $m_wP_{vs}/(k_BT_K)$ (`json:515-519`); same $P_{vs}$ fit |
| Vapor diffusivity | $2.178\times10^{-5}(T_K/273.15)^{1.81}$ m$^2$ s$^{-1}$, local $T$ in the residual, $T_0$ in $\tau$ (`material_properties.c:129-139`; `lunar_main.c:1088-1092`) | same law, local $T_K$ everywhere (`json:521-525`) |
| Gibbs–Thomson; temperature | implicit through the calibration $\lambda=a_1\varepsilon/d_0$; $d_0$ at $T_0$ (`lunar_main.c:1027-1037`) | $\lambda_c=\sqrt2W/(6d_0)$, $d_0$ at local $T_K$ (`json:533-537,664-669`) |
| Kinetics; thin-interface correction | $\tau=\varepsilon\lambda(\beta/a_1+a_2\varepsilon/D_{th}+a_2\varepsilon/D_v)$, correction on by default (`lunar_main.c:690,1094-1101`) | $\tau_\phi=\tau^{S041}/Q(\bar s)$ with $a_e=0.5539003-\pi\delta_a/4$ (`json:670-675,700-711,551-555`) |
| Antitrapping | none (`lunar_main.c:1048-1049`) | none as a current; replaced by a mobility enhanced along $\nabla\phi$ (S078 S1; `json:628-651`) |
| Contact angle / wetting | boundary condition $\partial_n\phi=\cos\theta\,\phi(1-\phi)/\varepsilon$ on wall faces, θ from Young's equation (`contact_angle/README.md:15-28`) | volume term $F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\lvert\nabla S\rvert_n$, θ a run condition 20–160° (`json:592-603,78-82`) |
| Interface width; choice | $\varepsilon=0.5\min(D_{heat}\beta,\,D_v\beta,\,d_0/(\beta_{uns}v_n),\,R)$ from `comp_eps.py` (`tool.py:105-109`) | $W$ between $h$ and derived upper bounds; value $W=h$ (`json:442-458`) |
| Mesh | $h=\varepsilon/\sqrt2$ (`interface_width_conventions.md:66`) | $h=0.15\,\mu$m, 600 × 320 on 90 × 48 µm (`json:330-336`, note 5 at `json:3`) |
| Conservation | water exact only at $\xi_v=1$ and above the air floor; energy in nonconservative form | water and energy in exact divergence form (S091 S8); contract gap $\le\delta_w\rho_i+\delta_a\rho_v$ (`json:3`, note 1) |
| Output | $\phi$, $T$, $\rho_v$ snapshots; `SSA_evo.dat` every step (`memory/MEMORY.md`, Solver) | contract: ice fraction, gas fraction, $T$ (°C), $\rho_v$ (`json:815-820`) |

## 1. Unknown fields and how grains enter

**A.** The fields are $\phi$ (1 in ice, 0 in air), $T$ in °C and $\rho_v$. The air fraction is $1-\phi$
(`assembly.c:121`). The regolith is "the domain wall, not a phase field" (`contact_angle/README.md:11`). Grains
in a pore geometry are bumps on the boundary of an igakit mesh (`lunar_main.c:344-346`). Heat does not
pass through grains, because no grain material is in the domain (`material_properties.c:15-119` has ice and
air only).

**B.** The fields are $\psi_s$, $\phi$, $\rho_v$ and $T_K$ (`json:5-54`). $\psi_s$ smooths the mask over a length
$\ell_s$:
$$\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m,$$
where $P_m$ is `pore_mask`, equal to 1 in pore and 0 in grain (`json:786-790`). Because the data do not
depend on time, $\psi_s$ is constant in time (S091 S1). The indicator used in every equation is the
monotone sharpening $S\equiv S_{sh}(\psi_s)$ with exponent $m=\ell_s/\xi_g$ (`json:503-507,563-567`). On a
flat wall, $S$ has the exponential profile of width $\xi_g$ (S049 S7). Two weights are built from it: the storage
weight $w=\delta_w+(1-\delta_w)S$ with $\delta_w=10^{-6}$ (`json:575-579,252-257`), and the gas factor
$a_g=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ with $\delta_a=10^{-5}$ (`json:587-591,258-263`).

## 2. Ice phase-field equation

**A** (strong form of `assembly.c:177-181`, with $M=\varepsilon/(3\tau)$ and $\alpha=\lambda/\tau$ from
`lunar_main.c:1103-1104`):
$$\tau\,\partial_t\phi=\varepsilon^2\nabla^2\phi-\phi(1-\phi)(1-2\phi)+\frac{\lambda\,\rho_{vs}(T)}{\rho_i}\,\phi^2(1-\phi)^2\,U,
\qquad U=\frac{\rho_v}{\rho_{vs}(T)}-1 .$$

**B** (`json:791-795`, functions at `json:563-723`):
$$w\,\tau_\phi(\partial_t\phi+G_{lim})=\nabla\cdot(S\,W^2\nabla\phi)-S\,f'(\phi)+S\,\lambda_c\,g'(\phi)\,U+F_{wet},$$
with $f'=2\phi(1-\phi)(1-2\phi)$, $g'=30\phi^2(1-\phi)^2$ and $U=\rho_v/\rho_{vs}(T_K)-1$. The growth
limiter $G_{lim}$ stops growth where $\rho_v<\epsilon_v\rho_{vs}$, with $\epsilon_v=10^{-3}$ (`json:688-693`).

*Same core.* Take B with no grains ($S=w=1$, $F_{wet}=G_{lim}=0$), set $W=\sqrt2\,\varepsilon$ and divide by 2.
This gives $\tfrac12\tau_\phi\partial_t\phi=\varepsilon^2\nabla^2\phi-\phi(1-\phi)(1-2\phi)+(5\varepsilon/d_0)\,\phi^2(1-\phi)^2U$.
In A, $\lambda=a_1\varepsilon\rho_i/(d_0\rho_{vs}(T_0))$ with $a_1=5$ (`lunar_main.c:886,1029-1037`).
A's coupling is therefore $(5\varepsilon/d_0(T_0))(\rho_{vs}(T)/\rho_{vs}(T_0))\,\phi^2(1-\phi)^2U$. The two
coincide at $T=T_0$. Away from $T_0$, A keeps $d_0(T_0)$ and B uses $d_0(T)$. (This equivalence is our own
algebra on the cited lines.)

## 3. Vapor equation

**A** (`assembly.c:188-191`, with $\phi_a^{eff}=\max(1-\phi,10^{-6})$ at `assembly.c:153`, `lunar_main.c:125`):
$$\phi_a^{eff}\partial_t\rho_v-\nabla\cdot(\xi_vD_v\phi_a^{eff}\nabla\rho_v)+(\xi_v\rho_i-\rho_v)\,\partial_t\phi=0,\qquad\xi_v=10^{-3}\ \text{by default (`lunar_main.c:170`)}.$$

**B** (`json:796-804,724-729,628-651`):
$$\partial_t\big[w(\rho_i\phi+a_g\rho_v)\big]+\nabla\cdot(S\,\mathbf J)=0,\qquad
\mathbf J=-\frac{D_v}{T_K}\Big[a_g\nabla(\rho_vT_K)+(1-a_g)\frac{\nabla\phi\,(\nabla\phi\cdot\nabla(\rho_vT_K))}{\lvert\nabla\phi\rvert^2+\delta_a^2/W^2}\Big].$$
The mobility tensor $a_g\mathbf I+(1-a_g)\nabla\phi\nabla\phi^T/N$ has eigenvalues in $[a_g,1]$ (S078 S1). In
ice, $a_g=\delta_a$ across the surface and $a_g\to1$ along its normal inside the interface. The physical
flux is $S\mathbf J$, which vanishes inside grains. The flux is written on $\nabla(\rho_vT_K)/T_K$, not on
$\nabla\rho_v$ (S078 S2). In B, vapor enters the ice equation only through $\lambda_cg'(\phi)U$. There is no
separate exchange source.

## 4. Energy equation

**A** (`assembly.c:183-185`): $\rho c_p\,\partial_tT=\nabla\cdot(\xi_Tk\nabla T)+\xi_T\rho_iL_{sub}\partial_t\phi$. Here
$\rho$, $c_p$ and $k$ are each linear in $\phi$ between ice and air (`material_properties.c:15-119`), and
$\rho c_p$ is the product of the two interpolants.

**B** (`json:805-813,652-663,736-741`):
$$\partial_t\big[C(T_K-T_0)+L_{sub}\,w\,a_g\rho_v\big]+\nabla\cdot\big(-k\nabla T_K+L_{sub}S\mathbf J\big)=0,$$
with $k=k_iw\phi+k_aw(1-\phi)+k_r(1-w)$ and $C=c_i\rho_iw\phi+C_gw(1-\phi)+c_r\rho_r(1-w)$. The grain is
basalt: $k_r=1.7$ W m$^{-1}$ K$^{-1}$, $\rho_r=2900$ kg m$^{-3}$, $c_r=840$ J kg$^{-1}$ K$^{-1}$
(`json:126-141`). $C_g$ is the ideal-gas value at $T_0$ (`json:539-543`). Subtracting $L_{sub}$ times the
water balance leaves conduction plus the latent source $L_{sub}\rho_i\partial_t(w\phi)$ (S091 S8).

## 5. Saturation vapor density and vapor diffusivity

Both models use the same $P_{vs}(T)$ fit: $K_0\dots K_5=-5865$, 22.24, 0.01375, $-3.403\times10^{-5}$,
$2.697\times10^{-8}$, 0.6918 (`material_properties.c:165-171`; `json:186-219,509-513`). They convert it to
a density differently:

- **A**: $\rho_{vs}=0.62\,\rho_{air}P_{vs}/(P_{atm}-P_{vs})$, with $\rho_{air}=1.341$ kg m$^{-3}$ fixed
  (`material_properties.c:159-180`, `lunar_main.c:137`).
- **B**: $\rho_{vs}=m_wP_{vs}/(k_BT_K)$ (`json:515-519`).

Their ratio at the same $P_{vs}$ is
$A/B=0.62\cdot1.341\cdot T_K\,k_B/\big(m_w(P_{atm}-P_{vs})\big)$. We evaluated it with $m_w=2.9915\times10^{-26}$ kg
and $k_B=1.380649\times10^{-23}$ J K$^{-1}$ (`json:156-166`):
- at 193.15 K ($P_{vs}\ll P_{atm}$): 0.73, so A is 27 % low;
- at 273.15 K, with $P_{vs}=611$ Pa read from the fit: 1.04, so A is 4 % high.

These match the figures stated in the work order.

The diffusivity law is the same, $D_v=2.178\times10^{-5}(T_K/273.15)^{1.81}$ m$^2$ s$^{-1}$
(`material_properties.c:132-139`; `json:521-525`). A uses the local $T$ in the residual but $D_v(T_0)$ in
$\tau$ (`lunar_main.c:1088-1092`). B uses the local $T_K$ in both. The derivation cites Massman (1998) for
this law (S078 symbol table). We did not check that citation.

## 6. Gibbs–Thomson, kinetics, thin-interface correction and antitrapping

**A.** There is no explicit curvature term; it was removed on 2026-07-21 (`model_description.md:20-21`). The
Gibbs–Thomson relation comes from the asymptotics of the equation in section 2, with
$d_0=\gamma_{ia}m_w/(\rho_ik_BT_0)$ computed once at $T_0$ (`lunar_main.c:1024-1027`,
`NASA_types.h:15-16`). The relaxation time is
$\tau=\varepsilon\lambda\,(\beta/a_1+a_2\varepsilon/D_{th}+a_2\varepsilon/D_v)$ with $a_2=0.1581$. The last two
terms are on by default (`lunar_main.c:690,1094-1101`). The code comment says the thermal term is
"over-weighted by 11-1300x" in its historical form (`lunar_main.c:1058-1065,1081-1083`). The kinetic
coefficient enters as `-beta_sub0`, not as $\alpha_c$ (`lunar_main.c:175`). There is no antitrapping current
(`lunar_main.c:1048-1049`).

**B.** All coefficients are evaluated at the local $T_K$ (`json:527-537,664-675`):
$$\lambda_c=\frac{\sqrt2W}{6d_0(T_K)},\qquad
\tau^{S041}=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\qquad
\beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT_K)}}{\alpha_c}.$$
The constant is $a_e=a_k-\pi\delta_a/4$, with $a_k=0.5539003$ recomputed in S087 S1. Dividing by
$Q(\bar s)$, a fitted travelling-wave ratio in the clipped tilt $\bar s=\lambda_cU$ (`json:694-711`; S049 S4),
corrects the kinetics at finite supersaturation. The fit error is $\le3.8\times10^{-4}$ (S087 S3). The
antitrapping current of the earlier steps was replaced by the normal-enhanced mobility of section 3. With it,
the first-order inner vapor profile is the one the antitrapping current gave (S078 S5–S6).

## 7. Contact angle and wetting

**A.** Cahn's wall energy on the domain boundary gives $\partial_n\phi=\cos\theta\,\phi(1-\phi)/\varepsilon$, with
$\cos\theta=(\gamma_{as}-\gamma_{is})/\gamma_{ia}$ (`contact_angle/README.md:15-28`; `assembly.c:81-87`). Static
angles were recovered within the 2° criterion in channel, droplet and wedge tests. The README says the
term "is not fully validated" for moving contact lines (`contact_angle/README.md:65-90`).

**B.** A wall energy on the diffuse wall, $H\int\lvert\nabla S\rvert f_w(\phi)$, gives the volume term
$F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\lvert\nabla S\rvert_n$ (S046 S2–S4; `json:598-603`). In the model
file, $\lvert\nabla S\rvert$ is floored:
$\lvert\nabla S\rvert_n=\big(S'^2\lvert\nabla\psi_s\rvert^2+\delta_a^2/W^2\big)^{1/2}$ (`json:592-597`; S087 S10).
The tilted equilibrium profile solves the equation exactly on a flat wall at any θ (S046 S5, rechecked with
$S$ in S050 S9). The estimated angle error is $\delta\theta\approx0.2235\,\cos^2\theta\,W^2\chi_c/(\xi_g\sin\theta)$
(S046 S13). No cap or bridge has been simulated.

## 8. Interface width, mesh and resolution

**A.** $\varepsilon$ is a decay length: the 1D profile is $1/(1+e^{-s/\varepsilon})$ (`interface_width_conventions.md:26`).
`comp_eps.py` sets $\varepsilon=0.5\min$ of four bounds: heat ($D_{heat}\beta_{HK}$), vapor ($D_v\beta_{HK}$),
kinetic and grain radius (`tool.py:105-109`). The work order gives $\varepsilon\approx0.86\,\mu$m at
−20 °C and $\alpha_c=10^{-3}$. The mesh is $h=\varepsilon/\sqrt2$, which is 4 elements per Karma width
$2\sqrt2\,\varepsilon$ (`interface_width_conventions.md:38,66`).

**B.** The profile is $\tfrac12(1-\tanh(r/(\sqrt2W)))$ (S078 symbol table), so its decay length is $W/\sqrt2$.
$W$ must lie between $h$ and the minimum of four upper bounds: curvature, heat jump, the Gibbs–Thomson gas
gradient, and coupling at 273.15 K (`json:446-450`). That is $0.15\le W\le0.186\,\mu$m (S107 S3). The value
rule is $W=\xi_g=h$ and $\ell_s=\sqrt{hR_{g,min}}=0.612\,\mu$m (`json:451,467,486`; S087 S8). This gives
775,376 unknowns (S087 S8).

*Comparison (our arithmetic).*
- **Decay length.** B's is $0.15/\sqrt2=0.106\,\mu$m. A's is 0.86 µm, 8.1 times larger.
- **Karma width.** B's is $2\sqrt2\cdot W/\sqrt2=2W$, which is 2 elements at $W=h$. A uses 4, its stated
  floor (`interface_width_conventions.md:66`).
- **Consequence.** B's interface is thinner but less resolved per element. The mesh-convergence test will show
  whether that is enough.

## 9. Conservation and output

**A.**
- *Water.* With $\xi_v=1$ and $\phi_a^{eff}=1-\phi$, the vapor row is
  $\partial_t[\rho_i\phi+(1-\phi)\rho_v]=\nabla\cdot((1-\phi)D_v\nabla\rho_v)$, so water is conserved exactly.
  With $\xi_v<1$ it is not. The deficit is $(1-\xi_v)$ times the change in vapor mass
  (`model_description.md:144`).
- *Energy.* $\rho c_p$ multiplies $\partial_tT$ and depends on $\phi$. Total energy therefore changes by terms
  in $T\,\partial_t(\rho c_p)$. This is our inference from `assembly.c:183-185`. No source we opened
  quantifies it.

**B.** Water and energy are pure divergence laws, so both are conserved exactly by the continuous equations
(S091 S8). The time derivatives are written by the chain rule. This is exact for $\phi\in[0,1]$ (S091 S3–S7;
`json:743-759`). The stored water exceeds the contract total by at most $\delta_w\rho_i+\delta_a\rho_v$ per
unit volume (`json:3`, note 1; `json:778-783`). The output contract is
$f_{ice}=S\phi_c$, $f_{gas}=S(1-\phi_c)$, $T=T_K-273.15$ and $\rho_v$, with $\phi_c=\min(\max(\phi,0),1)$
(`json:766-777,815-820`).

## 10. The spurious gas layer at the ice–grain contact

### 10.1 What produced spurious air in the hand-written line

The sources show two mechanisms. Neither is in `Residual_A1`, the residual the current solver solves.

1. **A numerical cascade (2026-05-05, `model_description.md:488-698`).** The code then had a sediment field
   frozen after `t_sed_freeze` and a vapor penalty $k_{pen}G_{pen}(\phi_i+\phi_s)(\rho_v-\rho_v^{eq})$. The
   penalty acted on the whole solid, ice plus sediment, and so across the ice–sediment contact
   (`model_description.md:154-158`). It entered without $\xi_v$, about 1000 times too large. Three other
   faults combined with it: an initial vapor density of $h_0\rho_{vs}$ inside the solid, a finite-difference
   Jacobian, and $k_{pen}=10^9$. Together they made the vapor equation an algebraic constraint. Newton then
   overshot $\rho_v$, the sublimation source oscillated, and $\phi_i$ fell below 0, which is spurious air
   (`model_description.md:676-690`). An earlier anchor $\rho_v^{eq}=(\phi_i+\phi_s)\rho_{vs}+\phi_a\rho_v$
   also "drained vapor from air into solid along the diffuse band" (`model_description.md:164`). The fixes
   were numerical, and both penalties were later switched off (`model_description.md:168,692-698`).
2. **A structural mechanism (doc 18).** In the three-phase formulation "F1", whose kernel is on branch
   `feat/diag-air-film` (`18_f2_implementation_plan.md:37`), air was the remainder
   $\phi_a=1-\phi_i-\phi_s$ of two separately evolving diffuse fields. On a curved grain the two profiles
   do not complement each other. A toy 2D solve, with no vapor, gave a minimum $\phi_a$ of −0.015, −0.022
   and −0.036 at grain radii 12, 8 and 5 $\varepsilon$, scaling as $0.18/R_s$. That toy shows the negative
   overshoot, "not a positive film" (`18_f2_implementation_plan.md:33`). The full statement of this
   "curvature-residual mechanism (H1)" is in doc 14 §8 of the archived practice round, which we did not open.

The current solver on `main` has no grain field (section 1). Setting $\phi\equiv1$ in `assembly.c:177-181`
zeroes every term: $f_1(1)=0$, the localizer $\phi^2(1-\phi)^2=0$, and $\nabla\phi=0$. The wall flux is
$\propto h'(1)=6\cdot1\cdot0=0$ (`assembly.c:18-20,84-87`). So ice against a wall is a steady state. The
current solver avoids the problem by keeping grains out of the domain. The cost is that grains are not
"anywhere" in a gridded mask (requirement 4.4): the mesh must conform to them.

### 10.2 Features of run 3 that prevent a gas layer by construction

Each statement below follows from the model file's equations.

1. **Gas is not a remainder.** $f_{ice}=S\phi_c$ and $f_{gas}=S(1-\phi_c)$, so $f_{gas}\ge0$ and
   $f_{ice}+f_{gas}=S$ identically (`json:766-777`). One field, $\phi$, splits the pore between ice and gas,
   and the grain is $1-S$, not a phase. The overshoot of mechanism 2 cannot occur: a gas layer at a grain
   requires $\phi<1$ there.
2. **A filled contact is an exact steady state.** Put $\phi\equiv1$ into `json:791-795`. Each $F_0$ term
   then vanishes:
   - $f'(1)=0$ and $g'(1)=0$;
   - $F_{wet}\propto\phi(1-\phi)=0$, with or without the floor in $\lvert\nabla S\rvert_n$;
   - $G_{lim}\propto\max(\partial_t\phi,0)=0$.

   $F_1=SW^2\nabla\phi=0$. This holds for any $S$, $U$, $T$ and θ (S043 S11). Vapor reaches $\phi$ only
   through $g'(\phi)U$, which is zero in bulk ice. Unlike mechanism 1, there is no penalty or exchange
   term that could push $\phi$ below 1 at the contact.
3. **The wetting term closes flat gaps.** On a flat wall at $U=0$, the first integral
   $\frac{d}{dy}[\psi(\tfrac{W^2}{2}\phi_y^2-f)]=-\psi_y[\tfrac12(W\phi_y+\sqrt2\cos\theta\,\phi(1-\phi))^2+\sin^2\theta f]$
   shows that no gas film of any thickness is stationary, for any θ in (0°, 180°) and any $W$, $\xi_g$
   (S047 S2–S3). It needs only a monotone wall profile, which $S$ is (S050 S8). As the gap closes, the gap
   energy falls with slope $\gamma_{iv}(1+\cos\theta)\psi'(h)>0$. This is weakest at 160°, where the total
   drop is $0.0603\gamma_{iv}$ (S047 S4). The surface that faces the grain moves as
   $\rho_i\beta_{sub}(w/\psi)v=\rho_{vs}[U-d_0\chi+d_0\bar p(1+\cos\theta)]$. The wall term adds growth
   and never opposes closing (S047 S5).
4. **Sharpening keeps the wall layer thin.** $S_{sh}$ smooths the mask over $\ell_s=0.612\,\mu$m, which
   limits the voxel-staircase tilt of the wall (S049 S6). It then restores a wall profile of width
   $\xi_g=0.15\,\mu$m, identical on a flat wall to the profile used in items 3 and 5 (S049 S7, S050 S8–S9).
5. **The gas foot is bounded.** At a contact line, gas under the ice lies below the nominal wall
   ($\psi<\tfrac12$), with $\ell_{foot}\le(\xi_g\lvert\cos\theta\rvert+0.49W)/\sin\theta$ (S047 S7–S8). At
   $W=\xi_g=0.15\,\mu$m and 160° this is
   $(0.15\cdot0.940+0.490\cdot0.15)/0.342=0.63\,\mu$m (our arithmetic). It matches S087 S12, where
   "foot $\ell_c\ge6.27\,\mu$m" is the bound $\ell_{foot}\le0.1\,\ell_c$. The foot gas volume is
   $\xi_g^2\lvert\cot\theta\rvert/2=0.0309\,\mu$m$^2$ per unit line length (S087 S12).
6. **Floors regularize storage, not phases.** $\delta_w$ keeps $w\tau_\phi>0$ in the wall layer, so the
   ice equation never degenerates. Inside grains the rate factor $S/w\to0$ freezes $\phi$ at its initial
   value 0 (S043 S12). $\delta_a$ sets the vapor storage and mobility in ice, $a_g\ge\delta_a$ (S071 S1, S5).
   Neither enters $f_{gas}$, which uses $1-\phi_c$ (`json:772-777`). Ice in grains is at most $\xi_g/2$
   per unit wall area, the pore volume moved by smoothing (S047 S9).
7. **Vapor flux weighting.** The physical flux $S\mathbf J$ vanishes in grains, and its isotropic part is
   $\delta_a$ in ice (S078 S1, neglected-effects table). So a gap can be fed only through the pore gas. An
   enclosed pocket stays as trapped gas, which the derivation calls physical (S047, neglected effects).

### 10.3 What only the planned test can confirm

The test is "no gas layer where growing ice meets a grain" (`goal_v3.md:172-173`). The arguments above
leave these points open.

- **Flat, static geometry.** Items 3 and 5 assume a flat wall, a flat ice surface and $U=0$. Curved grains
  change them by order $\xi_g\kappa_g$. At the model's values $\xi_g\kappa_{g,max}=0.060$, above the 0.05
  target. That bound was left out of the resolution bounds (S087 S14; `json:3`, note 3).
- **The wetting floor.** The proof in item 3 uses the exact $\lvert\nabla\psi\rvert$. The model's floor
  adds $-\sqrt2\cos\theta\,\delta_a\phi(1-\phi)$ throughout the pore. This is equivalent to a supersaturation
  shift $\lvert\cos\theta\rvert\delta_ad_0/W$, which for θ > 90° acts as undersaturation (S087 S10). At the
  wall its ratio to the closing drive $d_0(1+\cos\theta)/\xi_g$ (S043 S11) is, at 160° and $W=\xi_g$,
  $0.940\times10^{-5}/0.0603=1.6\times10^{-4}$ (our estimate). The wall drive decays as $e^{-d/\xi_g}$, so
  far from the wall the floor is not negligible against it.
- **The dynamic check was not of the model file.** S047 S6 relaxed the 1D S046 equation, with no sharpening,
  no floors and $U=0$, inside the derivation's check script. It was not the model file or the generated
  solver.
- **Discrete effects not covered by the proofs:**
  - the clamps and Min/Max kinks;
  - the $\psi_s$ snap at $t=0$ (`json:3`, note 2);
  - initial-map ice loss of up to $\xi_g/2$ per unit contact area (S071 S15);
  - two elements per Karma width (section 8);
  - no guaranteed discrete maximum principle.
- **Thin films.** A film thinner than a few $\xi_g$ still feels a residual wall curvature
  $\bar p(c-\cos\theta)$ that drives spreading or dewetting (S046, neglected effects).

## Open points

- `docs/model_description.md` is marked historical (lines 15–24). Its §13 describes the three-phase code of
  2026-05, not `Residual_A1`. The branch log it cites, `spurious_ice_sed_air_branch_log.md`, was not found
  under `docs/`.
- The H1 mechanism is fully stated only in doc 14 §8 of the practice-round archive, which we did not read.
  No source we opened shows a gas layer produced by the current solver on `main`.
- **Thin-interface default.** The code sets `-thin_iface_corr` on (`lunar_main.c:690`). Its help text
  (`lunar_main.c:692`) and `NASA_types.h:286` say the default is 0.
- **The phase-change rate.** `model_description.md:200` gives $\alpha=10\lambda/\tau$. The code uses
  $\lambda/\tau$ (`lunar_main.c:1104`).
- **Source of the $P_{vs}$ fit.** `model_description.md:231` attributes it to Alduchov and Eskridge. S078
  attributes $p_{ice}$ to Murphy and Koop (2005), Eq. (7). The model file takes the coefficients from
  `parameters.json`, and they equal the current code's. We checked neither paper.
- **Values not checked.** The production $\xi_v$ in the experiment files was not checked; the code default
  is $10^{-3}$. The value $\varepsilon\approx0.86\,\mu$m comes from the work order and was not recomputed.
- **Current-model energy error.** The size of the energy error in A is not quantified in any source we
  opened.
- **Questions from S107 (the model-file step).** S107 could not confirm that the file is byte-identical to
  S106. It skipped the JSON-schema check because `jsonschema` was not installed (S107, Questions).
- **Untested by simulation.** No run-3 prediction in section 10 has been tested. The angle error (S046
  S13) and the foot bound have not been measured.
