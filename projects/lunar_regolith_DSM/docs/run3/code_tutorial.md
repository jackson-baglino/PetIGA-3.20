# Run 3's model in code: a tutorial

For the author of the PetIGA solver, who knows C and PETSc but has not read the code generator. After reading
this you should be able to find any term of run 3's model in the generated C, run the model, change a term, and
check the Jacobian.

All code lives in the build checkout
`/Users/jacksonbaglino/PetIGA-3.20/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM` (a git worktree
on branch `fullrun/code`). Paths below are relative to it unless they start with `/`. The main checkout has no
`src/generated/` folder, so the model cannot be built or run there. Line numbers are those of the files on
2026-11-29.

## Overview

Run 3's agents wrote the model as data, not as C: a JSON file that lists the fields, constants, helper
functions and, for each field, the two terms of its equation. A Python script, `codegen.py`, turns that file
into C functions that evaluate the equations at one quadrature point together with their exact derivatives
(the Jacobian). A model-independent driver then runs those functions inside a PetIGA problem with the
solver's usual mesh, time stepping and output. No agent writes C, and nobody edits the generated C: you change
the JSON and regenerate.

The pipeline, in order:

1. **Model file**: `scripts/model_development/codegen/models/run3/run3_S107.json` (named after derivation step
   S107, the step of run 3 that wrote it).
2. **Generator**: `scripts/model_development/codegen/codegen.py`, with `exprparse.py` (the expression parser)
   and `model.schema.json` (the file format).
3. **Generated output**: `src/generated/gen_run3.c` (the C functions and one `GenModel` struct),
   `src/generated/gen_run3_contract.py` (the same field conversions in numpy, for test scripts), and
   `src/generated/gen_registry.c` (the list of every compiled model). The interface is `include/gen_model.h`.
4. **Solver side**: `src/generated_driver.c` (`GenRun`: selects the model, sets constants, builds the IGA, runs
   `TSALPHA`) and `src/assembly_generated.c` (the quadrature-point loop).
5. **Run**: `scripts/Studio/run_lunar.sh <geometry> <experiment> [tag] -- -residual_model generated
   -generated_model run3 -gen_<name> <value> ...`.

**Status.** The generated Jacobian of this model has passed its finite-difference check (Section 8). No physics
simulation of this model has been run, and its acceptance tests are still being built (Section 9).

## 1. The model file

### The equation format

Every equation has the strong form $F_0 - \nabla\cdot\mathbf F_1 = 0$, first order in time and second order in
space. $F_0$ is a scalar and $\mathbf F_1$ a vector (the minus sign is part of the format, so $\mathbf F_1$ is
*minus* the physical flux). The weak residual of field $i$ at basis function $N_a$ is

$$R_{ai} = N_a\,F_{0,i} + \sum_l \frac{\partial N_a}{\partial x_l}\,F_{1,il}$$

(`include/gen_model.h:11`, `src/assembly_generated.c:6`). Only natural boundary conditions are built in: a
zero normal flux where no Dirichlet value is set (`src/assembly_generated.c:10-11`).

An expression may use each field `u`, its time derivative `u_t`, its gradient components `grad_u_x`,
`grad_u_y`, `grad_u_z`, each fixed auxiliary field and its gradient, every constant, every earlier function,
`x, y, z, t` and `pi`. Allowed operators are `+ - * / **` and the functions `exp log sqrt tanh sinh cosh sin cos
Abs Max Min` (`exprparse.py:15-21`). Anything else is rejected before sympy sees it (`exprparse.py:47-79`).

### Fields

The fields are the unknowns, in degree-of-freedom (DOF) order. The array index is the one used in the
generated C.

| Field | C index | Units | Meaning (from the model file) | Bounds |
|---|---|---|---|---|
| `psi_s` | `u[0]` | 1 | smoothed pore indicator; 1 in pore space, 0 in grain | [0, 1] |
| `phi` | `u[1]` | 1 | ice phase field: 1 in ice, 0 in gas, 0 in grains | [0, 1] |
| `rho_v` | `u[2]` | kg/m³ | vapor density per unit gas volume | [0, `rho_i`] |
| `T_K` | `u[3]` | K | temperature in kelvin | none |
| `pore_mask` (aux) | `aux[0]` | 1 | grain geometry, fixed: 1 in pore space, 0 in grain; default 1 | — |

An auxiliary ("aux") field is read from a file and never solved for. A bound is enforced as a PETSc domain
error: a Newton trial state outside it makes the line search back off (`src/assembly_generated.c:82-87`).

### The four equations

Write $S = S_m(\psi_s)$ for the sharpened wall indicator (`S_sh`: a steepened version of $\psi_s$ with exponent
$m = \ell_s/\xi_g$), $w = \delta_w + (1-\delta_w)S$ for the storage weight (`w_wt`), and $a_g$ for the floored
gas factor $\delta_a + (1-\delta_a)\,\mathrm{clamp}(1-\phi)$ (`a_g`). The model file
(`run3_S107.json:785-813`) then states:

- `psi_s`: $\psi_s - \nabla\cdot(\ell_s^2\nabla\psi_s) = \mathrm{pore\_mask}$. This smooths the sharp grain
  geometry over the length $\ell_s$. It has no time derivative, so it is solved at every step.
- `phi`: $w\,\tau_\phi(\partial_t\phi + G_\mathrm{lim}) + S f'(\phi) - S\lambda g'(\phi)U - F_\mathrm{wet} -
  \nabla\cdot(S W^2\nabla\phi) = 0$, with $f'$ the double-well derivative (`f_dw`), $g'$ the tilt (`g_tl`),
  $U$ the supersaturation (`U_s`), $\lambda$ the coupling constant (`lam_c`), $G_\mathrm{lim}$ a growth limiter
  and $F_\mathrm{wet}$ the wetting term.
- `rho_v`: $\partial_t m + \nabla\cdot(S\mathbf J) = 0$, water mass per unit volume, with $m = w(\rho_i\phi +
  a_g\rho_v)$ and $\mathbf J$ the water flux of Section 4. $F_0$ is `dm_dt`, $\partial_t m$ written out by the
  chain rule.
- `T_K`: $\partial_t e + \nabla\cdot(-k\nabla T + L_\mathrm{sub} S\mathbf J) = 0$, energy per unit volume,
  with $F_0$ = `de_dt`.

Each helper (`S_sh`, `tau_phi`, `J_x`, ...) is one entry of `functions` (`run3_S107.json:495-784`), with its
units and a one-line description. The ids in those descriptions (S078, S087, S091, S103) name the steps of run 3's
derivation that fixed each equation or value, recorded in
`/Users/jacksonbaglino/PetIGA-3.20/projects/lunar_regolith_DSM/runs/model-development/full-run/20261125-201254/steps/`.

### Constants: four kinds

Each entry of `params` takes its value in one of four ways (`model.schema.json:212-233`):

- `value`: a number in the file (for example `rho_i` = 919.0 kg/m³);
- `from`: a member of the solver's `AppCtx`. Run 3 uses only `temp0`, the run temperature in °C set by
  `-temp` (`src/lunar_main.c:329, 867`). The file labels its units "K", but its description and every use
  (`T_0 = temp0 + T_off`) treat it as °C;
- `condition`: a run condition with no value in the file: `alpha_c` (condensation coefficient, 1e-4 to 1) and
  `theta` (Young contact angle of ice on the grain, in radians, 20° to 160°);
- `resolution`: a numerical length with no value in the file, with derived bounds, a chosen value and a mesh
  rule: `W` (ice–gas interface width), `xi_g` (width of the sharpened wall indicator) and `ell_s` (smoothing
  length of `psi_s`).

### The contract

Every generated model converts to and from four shared quantities: `ice_fraction`, `gas_fraction`, `T` (°C)
and `rho_v`. This "contract" lets test scripts set up and judge a model without knowing its fields. For run 3,
`ice_fraction` $= S\,\mathrm{clamp}(\phi)$, `gas_fraction` $= S(1-\mathrm{clamp}(\phi))$ and `T` = `T_K` − 273.15
(`run3_S107.json:815-820`). The inverse map (`from_contract`, lines 821-826) sets `psi_s` and `phi` to 0
where `pore_mask` = 0.

## 2. The generator

`codegen.py <model.json> --out src/generated/` does the following.

1. **Validate and parse.** It checks the file against `model.schema.json` and each expression with the
   whitelist parser (`codegen.py:43-67`). Each field, time derivative, gradient component, aux field and
   constant becomes a sympy symbol, and each symbol maps to a C array entry (`codegen.py:72-97`):
   `u[i]`, `ut[i]`, `gu[3*i+m]` ($\partial u_i/\partial x_m$), `aux[k]`, `gaux[3*k+m]`, `par[k]`.
2. **Keep functions named.** Function $k$ in file order becomes one C variable `f<k>`, computed once
   (`codegen.py:111-123`). Run 3 has 48 functions, `f0` to `f47`. Substituting them all into the equations
   did not finish generating in 10 minutes (comment at `codegen.py:111-115`).
3. **Residual.** `Point()` computes the functions the equations need, in order, then `F0[i]` and `F1[3*i+l]`,
   with common subexpressions factored out by `sympy.cse` into variables `s0, s1, ...`
   (`codegen.py:419-431`, `260-271`).
4. **Jacobian by the chain rule.** `chain()` (`codegen.py:308-340`) differentiates each function $f_k$ with
   respect to every variable $v$ it depends on, directly or through earlier functions:
   $$\frac{df_k}{dv} = \frac{\partial e_k}{\partial v} + \sum_{g}\frac{\partial e_k}{\partial f_g}\,\frac{df_g}{dv},$$
   where $e_k$ is the expression of $f_k$ and $v$ runs over `u_j`, `ut_j` and `(grad u_j)_m`. Each derivative
   becomes a C variable named `d<k>_<v>`: for example `d23_u2` is $\partial J_x/\partial\rho_v$, and
   `d23_g1_0` is $\partial J_x/\partial(\partial_x\phi)$. `jacobian_chain_terms()` (`codegen.py:343-363`) then writes every
   entry that is not identically zero, in the layout of `include/gen_model.h:12-15`:
   `J0u[i*nf+j]` $=\partial F_{0,i}/\partial u_j$; `J0ut` the same in $\partial_t u_j$; `J0g[(i*nf+j)*3+m]` in
   $\partial_m u_j$; `J1u`, `J1ut` at `[(i*3+l)*nf+j]`; `J1g` at `[((i*3+l)*nf+j)*3+m]`.
5. **Kinks.** `Max`, `Min` and `Abs` are differentiated as a step that is 0 at the kink itself, printed as
   `((arg) > 0.0 ? 1.0 : 0.0)` (`codegen.py:240-242`).
6. **Constants.** `FillParams()` writes each `value`, copies `user->temp0` for the `from` entry, and writes
   `NAN` for each condition and resolution length (`codegen.py:401-411`).
7. **The rest.** `ToContract`, `FromContract`, `Ranges` (bounds, self-test ranges and the size of the random
   time derivative), the name arrays, and `const GenModel gen_model_run3` (`codegen.py:452-502`). The header
   comment of the C file holds the sha256 of the model file and the whole model text (`codegen.py:388-396`).
8. **Units.** `units_report()` (`codegen.py:647-730`) uses pint to check each function and that each
   $\mathbf F_1$ has the units of $F_0$ times meters. Warnings are not fatal unless you pass `--strict-units`,
   which the model line's code step does.

`--check` regenerates in memory and exits 1 if any output differs from the files on disk (`codegen.py:750-753`).

Two documentation gaps:

- `model.schema.json:237` and `model.schema.agents.json:212` still say functions "are substituted before
  differentiation". The generator has used the chain rule since 2026-11-26. The two must give the same
  derivatives; `test_codegen.py:134-162` checks this numerically, at random points, for the models A1 and
  heat_psi, a two-field check model and run 2's final model, but not for run 3's.
- `model.schema.agents.json` is the version the agents read (written by `agent_schema.py`); it names the
  geometry `pore_mask`. `codegen.py` validates against `model.schema.json` and accepts either `pore_mask` or
  `psi` (`codegen.py:51-58`).

## 3. Finding a term in `gen_run3.c`

`gen_run3.c` has the embedded model text (lines 1-834), `FillParams` (837-901), `Point` (903-968),
`PointJac` (970-1296), `ToContract` (1298-1308), `FromContract` (1310-1324), `Ranges` (1326-1352) and the
`GenModel` struct (1360-1366).

To find a term: take its function name in the model file, count its position in `functions` from 0, and
look for `f<k>` in `Point` (and `d<k>_...` in `PointJac`). The full map:

> f0 `T_0`, f1 `m_sh`, f2 `P_vs`, f3 `rho_vs`, f4 `D_v`, f5 `beta_sub`, f6 `d_0`, f7 `C_g`, f8 `eps_rho`,
> f9 `a_e`, f10 `cos_theta`, f11 `S_sh`, f12 `dS_sh`, f13 `w_wt`, f14 `w_dt`, f15 `a_g`, f16 `gpsi_n`,
> f17 `F_wet`, f18 `N_pr`, f19–f21 `grT_x/y/z`, f22 `G_n`, f23–f25 `J_x/y/z`, f26 `k_v`, f27 `C_v`, f28 `lam_c`,
> f29 `tau_S041`, f30 `U_s`, f31 `rho_fl`, f32 `G_lim`, f33 `s_bar`, f34 `Q_s`, f35 `tau_phi`, f36 `f_dw`,
> f37 `g_tl`, f38 `m_t`, f39 `C_v_t`, f40 `e_t`, f41 `dm_dt`, f42 `dC_dt`, f43 `de_dt`, f44 `phi_c`,
> f45 `f_ice`, f46 `f_gas`, f47 `dm_c`.

`f38`–`f40` and `f44`–`f47` appear in no equation, so `Point` does not compute them. Constants follow the
order of `params`; the names are at `gen_run3.c:1358`. The ones you will meet most: `par[0]` `temp0`,
`par[1]` `alpha_c`, `par[2]` `theta`, `par[3]` `rho_i`, `par[13]` `L_sub`, `par[29]` `T_off`, `par[31]`
`delta_a`, `par[58]` `W`, `par[59]` `xi_g`, `par[60]` `ell_s`. Field $i$'s outputs are `F0[i]` and
`F1[3*i]` to `F1[3*i+2]`: `psi_s` 0–2, `phi` 3–5, `rho_v` 6–8, `T_K` 9–11.

## 4. Worked example: the vapor flux in the `rho_v` equation

**In the model file.** The `rho_v` equation's flux term (`run3_S107.json:798-802`) is
`"F1": ["-S_sh*J_x", "-S_sh*J_y", "-S_sh*J_z"]`, with (lines 610-651)

$$\mathbf J = -\frac{D_v}{T}\Big[a_g\,\nabla(\rho_v T) + (1-a_g)\,\nabla\phi\;G_n\Big],\qquad
G_n = \frac{\nabla\phi\cdot\nabla(\rho_v T)}{|\nabla\phi|^2 + \delta_a^2/W^2},$$

where $D_v = D_{wa0}(T/T_{wa0})^{n_{wa}}$ is the vapor diffusivity. In the gas ($a_g \to 1$) this is
$-D_v\nabla(\rho_v T)/T$. Inside ice ($a_g \to \delta_a$) the second term keeps only the part of
$\nabla(\rho_v T)$ along $\nabla\phi$. The physical flux is $S\mathbf J$, in kg/(m² s). $\mathbf F_1 = -S\mathbf J$
because the format's $\mathbf F_1$ is minus the flux.

**In `Point()`** (`src/generated/gen_run3.c`), x component:

```c
910:    const PetscReal f4 = par[26]*pow(u[3]/par[27], par[28]);
917:    const PetscReal f11 = pow(2*fmin(1.0/2.0, fmax(0, u[0])), f1)*(1 - 1.0/2.0*pow(2 - 2*fmax(1.0/2.0, fmin(1, u[0])), f1));
921:    const PetscReal f15 = par[31] + (1 - par[31])*fmin(1, fmax(0, 1 - u[1]));
924:    const PetscReal f18 = ((gu[3])*(gu[3])) + ((gu[4])*(gu[4])) + ((gu[5])*(gu[5])) + ((par[31])*(par[31]))/((par[58])*(par[58]));
925:    const PetscReal f19 = gu[6]*u[3] + gu[9]*u[2];
928:    const PetscReal f22 = (f19*gu[3] + f20*gu[4] + f21*gu[5])/f18;
929:    const PetscReal f23 = -f4*(f15*f19 + f22*gu[3]*(1 - f15))/u[3];
949:    const PetscReal s2 = f11*f23;
961:    F1[6] = -s2;
```

Read it as: `f4` $=D_v$; `f11` $=S$; `f15` $=a_g$; `f18` $=|\nabla\phi|^2+\delta_a^2/W^2$; `f19`
$=\partial_x(\rho_v T) = T\,\partial_x\rho_v + \rho_v\,\partial_x T$ (`gu[6]` is $\partial_x\rho_v$, `gu[9]` is
$\partial_x T$); `f22` $=G_n$; `f23` $=J_x$; `F1[6]` $= -S J_x$, the x component of field 2's flux. The y and z
components are `f24`/`f25` (930-931) and `F1[7]`, `F1[8]` (962-963). The same `s2` reappears in the energy
flux `F1[9] = f26*gu[9] - par[13]*s2` (965), that is $k\,\partial_x T - L_\mathrm{sub} S J_x$.

**In `PointJac()`.** For field $i=2$, component $l=0$, the entries are at `J1u[(2*3+0)*4 + j]` = `J1u[24..27]`
and `J1g[(24+j)*3 + m]`:

```c
1218:    J1u[24] = -s9;
1219:    J1u[25] = -s10;
1220:    J1g[75] = -s11;
1223:    J1u[26] = -s14;
1224:    J1g[78] = -s15;
1227:    J1u[27] = -s18;
1228:    J1g[81] = -s19;
```

with `s9 = d11_u0*f23` (1146: $\partial S/\partial\psi_s\cdot J_x$), `s10 = d23_u1*f11` (1147:
$S\,\partial J_x/\partial\phi$, through $a_g$), `s14 = d23_u2*f11` (1151), `s18 = d23_u3*f11` (1155), and the
gradient entries `s11`–`s21` (1148-1158) from `d23_g1_*`, `d23_g2_*`, `d23_g3_*` (1062-1072). The derivative of
$J_x$ with respect to $\partial_x\phi$, for instance, is

```c
1062:    const PetscReal d23_g1_0 = -d22_g1_0*f4*gu[3]*(1 - f15)/u[3] - f22*f4*(1 - f15)/u[3];
```

There is no entry in $\nabla\psi_s$: $J_x$ does not depend on it.

**In the point loop.** `Residual_G` multiplies `F1[3*i+l]` by $\partial N_a/\partial x_l$ and adds it to
`Re[a*nf+i]` (`src/assembly_generated.c:93-98`). `Jacobian_G` builds, for each trial function $N_b$,
`(J1u[k] + shift*J1ut[k])*N0[b] + sum_m J1g[k*3+m]*N1[b*dim+m]` (lines 136-138). It contracts that with
$\partial N_a/\partial x_l$ (line 146). `shift` is the `TSALPHA` factor $\partial\dot U/\partial U$.

## 5. The solver side

`src/lunar_main.c:1161-1190`: with `-residual_model generated`, the solver parses all its usual options and
derived quantities, then calls `GenRun` and skips its own three-field set-up. `GenRun`
(`src/generated_driver.c:529-629`):

1. **Selects the model** by `-generated_model <name>` from `gen_registry` (lines 26-50). Without the option, it
   takes the only compiled model, if there is just one. The build checkout compiles five models (`A1`,
   `candidate`, `check_two_field`, `heat_psi`, `run3`; `src/generated/gen_registry.c:10-17`), so give the name.
2. **Sets constants**: `FillParams`, then `-gen_<name> <value>` for any constant (lines 542-546). If a constant
   is still NaN, the run stops with "parameter X has no value; set it with -gen_X" (lines 547-550). This is
   why `alpha_c`, `theta`, `W`, `xi_g` and `ell_s` must be given: since 2026-11-25 run conditions and
   resolution lengths have no value in the model, so each run states them. Any other constant can be overridden
   the same way. Caution: `-gen_temp0` changes `temp0` in the kernels but not the default initial temperature,
   which reads `user->temp0` (line 176). Set the temperature with `-temp`.
3. **Builds the IGA** with the model's 4 fields on the same mesh options (`-geom_file` or `-Nx/-Ny/-Nz`,
   `-Lx/-Ly/-Lz`, `-p`, `-C`) (lines 53-78). It then reads the aux file from `-aux_file` or `-psi_file`; without one,
   `pore_mask` = 1 everywhere (lines 107-137).
4. **Initial state**: `-initial_cond <sol file>`, or else `from_contract` at every node of the contract values
   (ice, gas, T, rho_v). The default is (0, `pore_mask`, `temp0`, `hum0·rhovs0`) (lines 172-207). `-gen_init_contract
   ice,gas,T,rho_v` sets uniform values instead. `rhovs0` is the solver's own saturation density
   (`src/lunar_main.c:902`), which I did not compare with the model's `P_vs` fit.
5. **Dirichlet values** from `-gen_dirichlet "field:<x|y|z><0|1>=value,..."` (lines 139-169). The field
   name is the model's, and the value is in the field's units: for run 3, `T_K:y0=<kelvin>`. The example in the
   comment at line 15 (`T:x0=-20.5`) is for older models with `T` in °C.
6. **Time stepping**: `TSALPHA` with radius 0.5, the solver's adaptive-step settings, and a per-field Newton
   convergence test `GenConverged` (lines 594-616).
7. **Output** in the run folder: `gen_info.txt` (model, sha256, every constant's value), `sol_NNNNN.dat`
   (4 fields), `contract_NNNNN.dat`, `aux.dat`, `igasol.dat`, `gen_evo.dat` (domain integrals each step) and
   `SSA_evo.dat` (for restarts) (lines 21-24, 247-310, 504-527).

## 6. Running the model by hand

**The mesh rule.** Each resolution length has a chosen value and a number of elements per length. The mesh
spacing is the smallest of choice / elements_per_length (`model.schema.json:194`):

| Length | Choice (`run3_S107.json`) | Value | Elements per length |
|---|---|---|---|
| `W` | `h_m` | 1.5e-7 m | 1 |
| `xi_g` | `h_m` | 1.5e-7 m | 1 |
| `ell_s` | `sqrt(h_m*R_gmin)` | $\sqrt{1.5\times10^{-7}\,\mathrm{m}\times 2.5\times10^{-6}\,\mathrm{m}} = 6.1237\times10^{-7}$ m | 1 |

So $h$ = 0.15 µm. The model file's design domain is 600 × 320 elements on 90 × 48 µm
(`run3_S107.json:3`; 90 µm / 600 = 48 µm / 320 = 0.15 µm). The code step recorded the same five values it
passed to the Jacobian test (`.../steps/S110_codegen/code.json:21`, under the run folder above):
`-gen_alpha_c 0.01 -gen_theta 1.2 -gen_W 1.5e-07 -gen_xi_g 1.5e-07 -gen_ell_s 6.123724356957945e-07`. The
`alpha_c` and `theta` there are test values, not physical choices (`code_step.py:31-33`). If you use a coarser
mesh, `W`, `xi_g` and `ell_s` must change with it. `h_m` itself enters no kernel; it is used only in the
bounds and choices.

**Inputs you need.** I found no geometry `.opts` with this mesh in the build checkout's `inputs/`. A new
one needs at least `-dim 2 -Lx 9.0e-5 -Ly 4.8e-5 -Nx 600 -Ny 320 -Nz 1 -periodic 0` and `-delt_t`. First
search `inputs/scratch/` for an existing file (project rule). You also need an aux file for `pore_mask`
(`scripts/model_development/codegen/write_state.py aux`, or a setup script like `setup_JAC.py` in
`studies/full_run/tests/`) and an experiment `.opts` (`-temp`, `-humidity`, `-t_final`, output cadence).

**The command.** This is one simulation; under the project's one-run rule, you launch it. Run it from the build
checkout, so that the run script builds that checkout:

```bash
cd /Users/jacksonbaglino/PetIGA-3.20/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM
LUNAR_PROJECT_ROOT="$PWD" ./scripts/Studio/run_lunar.sh <geometry> <experiment> run3 -- \
  -residual_model generated -generated_model run3 \
  -gen_alpha_c <1e-4 to 1> -gen_theta <radians> \
  -gen_W 1.5e-7 -gen_xi_g 1.5e-7 -gen_ell_s 6.1237e-7 \
  -psi_file <absolute path to pore_mask .dat> \
  [-gen_init_contract <ice>,<gas>,<T in °C>,<rho_v>]  [-gen_dirichlet "T_K:y0=<K>,T_K:y1=<K>"]
```

Flags after `--` go to the binary after the three `.opts` files, so they override them
(`scripts/Studio/run_lunar.sh:166-182`). `LUNAR_PROJECT_ROOT` selects the checkout that is built and run
(line 111). The run script sizes ranks with the `-dof` in `solver.opts` (3 if unset, line 235), not the model's 4
fields.

## 7. Changing a term and regenerating

1. Copy the model file under a new `name` (for example `run3b`), so that `gen_run3.c` stays as the reference.
   A file with the same `name` overwrites `gen_run3.c`.
2. Edit the expression, for example a function's `expr` or an equation's `F0`/`F1`. Add a new constant to
   `params` with its units.
3. Regenerate from the build checkout (the code step's command, `code_step.py:92-93`):
   ```bash
   venv_workflows/bin/python scripts/model_development/codegen/codegen.py <model.json> --out src/generated/ --strict-units
   ```
   It prints `REJECTED: ...` for a format error, or `units warning: ...`. It writes `gen_<name>.c`,
   `gen_<name>_contract.py` and a new `gen_registry.c`.
4. `make` (the makefile compiles every `src/generated/*.c`, `makefile:53`).
5. Check the Jacobian (Section 8) before any physics run.
6. Later, `codegen.py <model.json> --out src/generated/ --check` confirms the committed C matches the model.
   The unit test that checks committed files covers only `models/*.json`, not `models/run3/`
   (`test_codegen.py:112-116`), so run `--check` on run 3's file yourself.

In the model line, `code_step.py` does steps 3–5 automatically. It copies the model into the checkout under the
fixed name `candidate` (`code_step.py:87-90`), so the locked tests always run `-generated_model candidate`.

## 8. How the Jacobian is checked

`-test_generated 1` runs `SelfTest` (`src/generated_driver.c:383-502`) and exits without time stepping. It:

- draws a random state, each field uniform in its `test_range` (chosen away from the clamps; for run 3,
  `psi_s` in [0.6, 0.9] and `phi` in [0.2, 0.8]), and a random time derivative of size `rate`;
- compares the assembled Jacobian times a random direction $v$ with central finite differences, in three
  modes. "U" uses step $h = 10^{-6}$, which `-test_generated_h` overrides. "U_t" uses $h_t = 1$ and shift
  $10^4$, so that the stiffness part cancels. "both" uses shift 10;
- prints, per field and mode, the worst $\|Jv - \mathrm{FD}\|/\|Jv\|$ over 3 directions (lines starting
  `TEST_GENERATED`).

The step $h$ has been $10^{-6}$ since 2026-11-28. At $10^{-7}$ the error on run 3b's model scaled as $1/h$, which
is round-off (comment at lines 398-401). `studies/full_run/tests/check_selftest.py` grades the output. The locked
Jacobian test (id `JAC` in `studies/full_run/tests/tests.json:4-31`) reads a two-disk grain file and requires a
worst value below $10^{-6}$. It runs through `run_test.py`, which enforces the run caps.

**Result for run 3's model.** The code step of run 3 (step S110) passed:
`runs/model-development/full-run/20261125-201254/steps/S110_codegen/code.json:19-46` (main checkout). The worst
value was 1.722645e-07 (mode U, field `rho_v`). That step compiled the S107 workspace model under the name
`candidate` (`code.json:2`). Its sha256 (571e…) differs from the one in `gen_run3.c`'s header (0fc1…), as
expected, since at least the `name` differs. I did not confirm that the two files are otherwise identical.
Their generated `Point` functions start at the same line and the flux lines match
(`gen_candidate.c:903, 929, 961`).

To repeat the check by hand on `gen_run3.c`, add `-test_generated 1` and `-generated_model run3` to the command
of Section 6, with the five `-gen_` values and a `-psi_file`.

## 9. What has not been done

- No physics simulation of run 3's model has been run. The only executions on record are the code step's
  Jacobian self-tests (steps S108 to S110; S110 passed).
- Its acceptance tests (the physical checks a model must pass, such as mass conservation in a closed box) are
  still being built.
- I found no geometry file for the model's 600 × 320 mesh (Section 6).
- The chain-rule Jacobian has been compared with the inlined derivative for other models but not for run 3's
  (Section 2). For run 3 the evidence is the finite-difference test of Section 8.
