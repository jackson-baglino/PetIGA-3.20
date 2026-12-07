# ParaView macros

These are the source copies. ParaView runs the copies in `~/.config/ParaView/Macros/`; after editing a file
here, copy it there (or link it; see Install). Every macro works on both kinds of run (2026-12-07):

- **Runs without sediment** (the hand-written model; VTK arrays `IcePhase`, `Temperature`, `VaporDensity`).
- **Runs of a generated model** (`-residual_model generated`, a `gen_info.txt` in the run folder; VTK from
  `postprocess/plot_fields.py`: `IcePhase`, `AirPhase`, `SedPhase`, `Temperature` in C, `VaporDensity`, and
  the model's own fields as `model_<name>`), with or without sediment.

| Macro | What it does | With sediment | Generated model |
|---|---|---|---|
| `split_phases.py` | One IsoVolume per phase, where that phase has the largest fraction (a "phase dominance" filter). | adds a sediment volume | same as left |
| `setup_movie_view.py` | The movie scene: ice, air colored by `VaporDensity`, sediment in solid regolith color; camera and frame locked to the data for Save Animation. | sediment volume | same as left |
| `plot_rhovsI.py` | Saturation vapor density, curvature, Gibbs–Thomson correction, supersaturation. | curvature left out inside sediment | the model's own law, `d0` and width from `gen_info.txt`; curvature from `model_phi` |
| `plot_growth_rate.py` | The hand-written model's interface velocity split into curvature and phase change. | — | refused, with the reason |
| `verify_curvature.py` | Test of `plot_rhovsI.py`'s curvature against analytic circles (run with `pvpython`, not a button). | — | — |

## Install

ParaView → Macros → Add new macro… copies the file. To keep one copy instead, link each file:

```bash
for f in split_phases setup_movie_view plot_rhovsI plot_growth_rate; do
  ln -sf "$PWD/scripts/paraview_macros/$f.py" ~/.config/ParaView/Macros/$f.py
done
```

## Test (headless)

```bash
PV=/Applications/ParaView-6.1.1.app/Contents/bin/pvpython
$PV scripts/paraview_macros/verify_curvature.py          # PASS within 5 % on analytic circles
```

On 2026-12-07 the four macros were run headless on the spring rerun (generated model, sediment) and on a
75-day lens run without sediment: the split volumes tile the spring box exactly (ice + air + sediment =
the box area; sediment area = the two cores' area), the no-sediment split matches the old macro's areas,
`plot_rhovsI` gives the model's saturation value (8.8436e-4 kg/m3 at -20 C) and an equipartition ratio of
1.04, and `plot_growth_rate` refuses the generated run and runs unchanged on the other.
