# ParaView macros

The macros ParaView shows are links from `~/.config/ParaView/Macros/` to the files here, so an edit here is live
at the next click (each macro reloads `lib/pv_dsm.py` when it runs). Every macro works on both kinds of run:

- **Runs without sediment** (the hand-written model; VTK arrays `IcePhase`, `Temperature`, `VaporDensity`).
- **Runs of a generated model** (`-residual_model generated`, a `gen_info.txt` in the run folder; VTK from
  `postprocess/plot_fields.py`: `IcePhase`, `AirPhase`, `SedPhase`, `Temperature` in C, `VaporDensity`, and the
  model's own fields as `model_<name>`), with or without sediment.

| Macro | What it does |
|---|---|
| `split_phases.py` | One volume per phase (where that phase has the largest fraction), each colored by its own field: ice by `IcePhase` (cmocean ice), air by `VaporDensity` (dense) or, with `PV_AIR_COLOR_BY=Supersaturation`, by ρ_v/ρ_vs − 1 (balance, centered on 0), sediment by `SedPhase` (turbid). Color bars on. |
| `setup_movie_view.py` | The movie scene with the same phases and maps, color bars off, camera and frame locked to the data for File → Save Animation. Same `AIR_COLOR_BY` setting (default vapor density). |
| `plot_rhovsI.py` | Saturation vapor density, curvature, Gibbs–Thomson correction, supersaturation. A generated model's run uses its own law, `d0` and width (W/√2) from `gen_info.txt` and the curvature of `model_phi`; points inside sediment are left out. Prints each line once per time. |
| `plot_growth_rate.py` | The hand-written model's interface velocity, split into curvature and phase change. Refuses a generated model's run, with the reason. |
| `film_finder.py` | Over every snapshot: the largest gas share next to sediment under ice, inside the ice, and gas enclosed by ice (bubbles). Writes `<run>/film_finder.csv`, plots the measures against time and prints the flagged snapshots with their VTK files. |

`lib/pv_dsm.py` holds what the macros share: the run's folder and `gen_info.txt`, the phase-dominance filter,
the saturation law (one copy, used by `plot_rhovsI`, `split_phases` and `setup_movie_view`), the cmocean presets,
coloring, and print-once for Programmable Filters. It is not in the Macros folder, so it is not a button.

Colormaps: `postprocess/colormaps/cmocean_{ice,dense,balance,turbid,thermal}.json`, exported with
`postprocess/make_cmocean_preset.py` (cmocean 3.0.3, `venv_lunar`); imported into ParaView on first use.

## Install

```bash
for f in split_phases setup_movie_view plot_rhovsI plot_growth_rate film_finder; do
  ln -sf "$PWD/scripts/paraview_macros/$f.py" ~/.config/ParaView/Macros/$f.py
done
```

Then restart ParaView once. A macro that cannot find `lib/` through its link falls back to `PV_DSM_ROOT` (the
project folder), else this project's default path.

## Test (headless)

```bash
PV=/Applications/ParaView-6.1.1.app/Contents/bin/pvpython
$PV scripts/paraview_macros/verify_curvature.py          # plot_rhovsI's curvature on analytic circles: PASS within 5 %
```

`verify_curvature.py` is a test, not a button, so it is not linked into the Macros folder.

Checked 2026-12-07 with pvpython on the spring rerun (generated model, sediment), a 75-day lens run without
sediment, and two planted flaws (a bubble in the ice shell, a gas film at a core):

- the split volumes tile the spring box exactly (ice + air + sediment = the box area; sediment = the cores' area;
  ice = the solver's own integral), and the run without sediment splits exactly as the old macro did;
- `plot_rhovsI` gives the model's saturation value (8.8436e-4 kg/m3 at -20 C) and an equipartition ratio of 1.04;
  `verify_curvature` passes unchanged (worst 0.88 %);
- `film_finder` flags both planted flaws at the right file, finds the spring run clean (film at most 1e-15), and
  flags the lens run from 861 h, where the ice closes around a gas pocket at the throat (a real pinch-off;
  `~/SimulationResults/review_scratch/2026-12-07_film_finder/lens_step3194_861h.png`).
