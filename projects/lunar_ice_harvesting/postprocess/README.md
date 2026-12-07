# Postprocessing

```bash
pip install numpy matplotlib scipy igakit
```

`igakit` is needed only by `plot_fields*.py` (VTK conversion); the rest run on
numpy + matplotlib + scipy. Everything renders through the `Agg` backend, so
these work headless on HPC.

---

## Running it

The whole sweep is one script, and it is what the run drivers call — so a local
run, an HPC run and a rerun of a downloaded folder all produce the same thing:

```bash
bash postprocess/run_postprocess.sh <run_folder>      # one run
bash run_batch_postprocess.sh <batch_folder>          # every run in a batch
```

`run_postprocess.sh` and a copy of this directory are staged into every run
folder, so a downloaded result can be reprocessed with no source tree present.

## Where output goes

```
<run>/
  plots/            every figure
    porosity.png
    ssa.png
    mass.png
    mass/           per-phase mass breakdown
    timestep.png
  vtkOut/           plot_fields.py output
```

Figures go in `plots/`, and only figures. `plot_fields.py` writes to `vtkOut/`
because it is a format conversion for ParaView, not a figure.

---

## The scripts

| Script | Reads | Writes |
|---|---|---|
| `plot_porosity.py` | `SSA_evo.dat` | porosity + interface density vs time, shared axes |
| `plot_ssa.py` | `SSA_evo.dat`, `-grains_file` | ice-air surface area vs time |
| `plot_mass.py` | `igasol.dat`, `sol_*.dat` | phase mass vs time, total and per phase |
| `plot_timestep.py` | `outp.txt` | adaptive time-step history |
| `plot_fields.py` | `igasol.dat`, `sol_*.dat` | `.vts` snapshots for ParaView |
| `plot_fields_highres.py` | same | same, supersampled |
| `wedge_gt_velocity.py` | `vtkOut/`, staged `.opts` | measured vs. Gibbs-Thomson `v_n` on the two centreline menisci (wedge geometries only) |
| `vapor_movie.py` | `pf.pvd`, `vtkOut/solV_*.vts`, staged `.opts` | `plots/vapor_movie.mp4`: ice on cmocean ice over the air's supersaturation on cmocean balance; `--tracers` adds particles along the vapor flux (`plots/vapor_movie_tracers.mp4`). 2D only, needs ffmpeg |
| `pplib.py` | — | shared helpers, not a plotter |
| `ice_bodies.py` | `sol_*.dat` (or `vtkOut/`), staged `.opts` | plan tool T1: per ice body area, center of mass, extent, faces on the pore axis, wall contacts, their velocities and accelerations, merge/split events; `--at COL=VALUE` samples at a fixed position or gap |
| `water_budget.py` | `SSA_evo.dat`, `bflux.dat`, snapshots | plan tool T2: ice lost, vapor held, outflow, closure error, heat per kg, recapture fraction |
| `section_flux.py` | snapshots | plan tool T3: vapor and heat flux through any line; `--check-face` compares with `bflux.dat` |
| `type_summary.py` | a manifest of runs | plan tool T6: one CSV and one checked figure per simulation type |
| `figcheck.py` | — | overlap and font-size check for any matplotlib figure (used by the tools above) |
| `run_health.py` | each run's job log, `outp.txt`, `solver_evo.dat`, `resolution.dat`, `SSA_evo.dat` | how well each run of a batch ran: completed, wall time, steps, Newton/Krylov, rejections, rollbacks, steps at dtmax, phi range, Pi; a markdown table for the batch report (`--md`, `--csv`) |

The measurement tools (`ice_bodies`, `water_budget`, `section_flux`) read the
spline itself from `sol_*.dat` + `igasol.dat` (`pplib.iter_snapshots`), not
`vtkOut/`: the `.vts` files hold control-point values, which smooth the field
and sit at uneven points near the boundary. They are on demand, not in the
sweep. Tests: `venv_ice_harvesting/bin/python -m unittest discover -s postprocess/tests -t .`

Batch reports: one `REPORT_<type>.md` per downloaded batch, in the batch
folder, with the health table from `run_health.py` and figures in
`<batch>/report_figures/`; `scripts/md2pdf.py REPORT_<type>.md --landscape`
renders the PDF next to it (headless Chrome; figures print at their own DPI).

`plot_fields_highres.py` is deliberately **not** in the sweep: it is slow and
only wanted on demand.
`vapor_movie.py` is on demand for the same reason (about 1 min plain and 2 min
with tracers for a 62-snapshot, 600k-node run) and because it needs ffmpeg. It
reads `vtkOut/`, so run the sweep first:

```bash
python3 postprocess/vapor_movie.py --dir <run>              # ice + supersaturation
python3 postprocess/vapor_movie.py --dir <run> --tracers    # + vapor-flux tracers
```

The tracers are a visualization, not model output: they follow the direction
of the model's vapor flux, `-phi_a grad(rho_v)`, with the speed rescaled so a
particle moves `--dmax` um per frame at a typical flux (the median over snapshots
of the 90th percentile of the air's flux). With the physical `D_v`, vapor drifts at
`D_v |grad ln rho_v|`, about 0.1 to 0.3 mm/s in the stage-0b runs, so it crosses a
pore in seconds, far less than the hours between snapshots, so read direction and relative
speed, not absolute speed. Each movie also writes `<name>_first.png`, the poster
frame to give PowerPoint. It replaces the capability of the retired
`scratch/make_field_movie.py` (raw vapor density on `amp`, no tracers).

```bash
python3 postprocess/plot_fields_highres.py --dir <run> --n-per-elem 4
```

### Two things worth knowing before reading the numbers

**Porosity is exact, not inferred from the domain size.** `Integration()` in
`src/assembly.c` accumulates `phi` and `1-phi` over the same quadrature, so
`porosity = tot_air / (tot_ice + tot_air)` needs no `-Lx`/`-Ly` and stays
correct under `-axisym`, where both integrals carry the same `2*pi*r` weight
and the ratio cancels it.

**The SSA column is not an area.** `monitoring.c` writes
`int phi^2 (1-phi)^2 dV / eps`. For the logistic equilibrium profile that
integral is `eps/6` per unit interface, so `plot_ssa.py` reports
`6 * column_0` as a length (2D) or area (3D). That factor assumes the
interface is at its equilibrium profile and resolved by the mesh — a smeared
interface reads high, so early-time values from an IC written at a different
`eps` are not trustworthy.

**The Gibbs-Thomson check is a difference of two nearly equal numbers.**
`wedge_gt_velocity.py` predicts `v_n = (sigma - d0*chi)/beta` on the two
centreline menisci of a wedge-band run. Two things about it are easy to get
wrong and both change the answer by tens of percent:

- It uses the **unscaled** `-d0_sub0` / `-beta_sub0`. The run header also
  prints `beta_sub (SCALED = beta0*rho_vs/rho_ice = beta_HK)`; that is the
  Hertz-Knudsen coefficient and pairs with an absolute density difference, not
  with a `sigma`-normalized one. Confusing them is an error of `rho_ice/rho_vs`,
  about 1e6.
- `sigma` and `d0*chi` agree to roughly 10 %, so `v_n` is their residual and a
  1 % error in `sigma` is a ~10 % error in `v_n`. `sigma` is therefore read by
  extrapolating the vapor-side profile back to the `phi=0.5` crossing, not by
  sampling at a fixed standoff. The script prints how far the prediction moves
  under the alternative readings — read that line before trusting the ratio.

**`tau_sub` does not deliver the `beta_sub0` you asked for.** On the wedge batch
the solver runs 18 % slow against Gibbs-Thomson, and the whole shortfall is in
the kinetic coefficient: fitting `sigma = beta*v_n + d0*chi` freely recovers
`d0` to 0.05 % but puts `beta` within 0.3 % of

```
beta_bare = tau_sub*d0_sub0/eps^2 = beta_sub0 + a1*a2*eps*(1/diff_sub + 1/dif_vap)*rho_ice/rho_vs
```

`ice_harvesting_main.c:822-833` inflates `tau_sub` by those two `a2` Karma-Plapp
thin-interface terms so the asymptotics can subtract them back off and land on
`beta_sub0`. The measurement says the subtraction never happens — the interface
responds to the uncorrected coefficient. At `eps = 8.58e-7 m`, `T = -20 C` the
two terms are 13.1 % (thermal) and 4.7 % (vapor) of `tau_sub`'s bracket, hence
`beta_bare/beta_sub0 = 1.217` and a ratio of `0.822`. `wedge_gt_velocity.py`
prints `beta_eff/beta_bare` and draws `beta_sub0/beta_bare` on the ratio panel:
when the measurement sits on that line, the shortfall is calibration, not physics.

The deficit is a constant factor, not a friction — identical on fronts whose
speeds differ 60x — which rules out grid pinning. It is untested away from this
`(eps, beta_sub0, T)` point; the cheap falsifier is a short run at
`-beta_sub0 5.9216e4`, which predicts a ratio of **0.316**, not 0.82.

**The ripple in `v_n` is the reading, not the ice.** `|v_n| * T_ripple` equals
one control-point spacing on every moving front, so each front ripples at its
own period `dx/|v_n|`. It comes from `.vts` carrying p=2 B-spline control
coefficients rather than field values, compounded by locating `phi=0.5` from
two samples. The default `--interface tanh` fits `atanh(2*phi-1)` across the
whole band and cuts it ~3x; `--source vtkOut_highres` cuts it a further ~5x.

The script only fires where `-wedge_apex_x` is declared; both run drivers gate
on it, so other geometries skip silently.

### `pplib.py`

Import from here rather than rederiving; every one of these previously existed
as two to five copy-pasted variants that had drifted apart.

- `load_ssa`, and the column constants `SSA ICE TIME STEP DT AIR RHOV MASS`
- `read_opts`, `opt_float`, `grain_radii` — recover a run's settings and its
  packing from the `.opts` staged in the run folder
- `rho_vs`, `supersaturation` — mirror the solver's `RhoVS_I` exactly
- `read_vts`, `step_of`, `step_times`
- `auto_time_unit`, `in_time_unit`

---

## `scratch/`

Retired scripts, kept only so one can be pulled back out. **Pending deletion.**
See `scratch/README.md` — it names the capability that went away with the cut
(1D profiles, energy, generic scalars) and how to restore it.
