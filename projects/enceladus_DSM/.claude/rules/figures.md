---
paths:
  - "studies/keff_sintering/figures/**"
---

# Manuscript figures

The figure system is documented in `studies/keff_sintering/figures/FIGURE_SYSTEM.md`.
Read it before changing any figure. The contract:

- **Rules, not literals.** Every style value (font sizes, colours, line
  widths, dpi, page size, layout dimensions) lives in `figure_rules.toml` and
  reaches a figure through `figlib.style`. A figure module in `figs/` never
  writes one. `tests/lint_figs.py` enforces this and the builds run it first.
  Literals in data coordinates (ticks, limits, positions) are allowed.
- **One reader, one analysis module.** Figures read data only through
  `figlib.data` (by registry run id) and compute numbers only through
  `figlib.analysis`. A missing primitive is added to `figlib` with a test in
  `tests/`, never written inline in a figure module.
- **The registry is the record.** Every run a figure reads is named in
  `figure_registry.json` (local and HPC directory). The runner refuses a
  figure that reads an unregistered run. Regenerate the run list with
  `make_registry.py`; edit `figures` and `inputs` by hand.
- **Figure modules are thin and declarative.** Pick a layout from the rules,
  call `figlib` helpers, return `(fig, values)`. Every number a caption quotes
  comes from `values`, through a `{placeholder}` in `captions/`.
- **Iterate with `build_figures.py`; make batches with `build_batch.py`.**
  A batch needs a clean tree and records the commit. Never copy figure files
  by hand into a batch folder.
- **Frozen figures.** A figure marked `"frozen": true` in the registry has
  been approved. Do not change what it shows without the user's say-so; the
  batch fails if its values or pixels move unless the user passes
  `--accept <Figure>`.
- **Finish the planned task first.** If you see an improvement while doing
  planned figure work, write it in `figures/BACKLOG.md` with the date and the
  reason, finish the task, and raise it with the user at the end.
