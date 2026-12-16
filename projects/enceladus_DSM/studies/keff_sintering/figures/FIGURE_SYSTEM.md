# How the manuscript figures are built

Built 2026-12-03 so that every figure is made the same way, every change to
a shared setting reaches every figure, and a batch rebuilds only what
changed. The plan and its critic review:
`~/.claude/plans/pasted-content-id-3396-there-are-flickering-sky.md`.

## The pieces

| File | What it is |
|---|---|
| `figure_rules.toml` | The rules: page size, fonts, colours, line widths, labels, normalization, layouts. The only place a style value lives. |
| `figure_registry.json` | Which simulations feed which figure. `runs`: each run's local and HPC directory (HPC read from the run's own `outp.txt`). `figures`: each figure's variants, with module, arguments, caption template and runs. |
| `make_registry.py` | Regenerates `runs` and `run_sets` from the campaign folder. `figures` and `inputs` are edited by hand. |
| `figlib/style.py` | Applies the rules and holds the shared drawing helpers (panel labels, circled instants, the ice swatch, the supersaturation bar, snapshot fields). |
| `figlib/data.py` | The only data readers. Runs are loaded by registry id, never by globbing a folder. |
| `figlib/analysis.py` | The only place numbers are computed: normalization, state-law fits, local exponent, temperature collapse. |
| `figlib/check.py` | Hard checks before saving: every text at least 8 pt, no overlapping texts, nothing off the page, page size limits. |
| `figlib/runner.py` | Builds one figure in a clean subprocess and records every file it read. |
| `figlib/build.py` | Fingerprints a figure's inputs. |
| `figs/figN.py` | One thin module per figure. Its variants are functions in the same file. |
| `captions/` | Caption templates. Numbers enter only as `{placeholders}` from the figure's `values.json`. |
| `build_figures.py` | The iteration path: builds named figures into a scratch folder, on uncommitted code if need be. |
| `build_batch.py` | Makes a batch: rebuilds what changed, copies the rest. Needs a clean tree. |
| `tests/` | `lint_figs.py` (the rules for figure modules), `test_analysis.py` (the numbers, on synthetic data), `verify_build_system.py` (change detection). Each writes its result to a `.txt` here. |
| `BACKLOG.md` | Ideas noticed during planned work, parked until the user agrees. |

## Making figures

```bash
# iterate on one figure (scratch output, no change detection)
venv_enceladus/bin/python studies/keff_sintering/figures/build_figures.py Figure6:6C

# a batch for the manuscript (commit first)
venv_enceladus/bin/python studies/keff_sintering/figures/build_batch.py
```

A batch goes to `/Volumes/Seagate/enceladus_DSM/EnceladusDSMFigures_<date>[_N]/`.
- Each figure's manuscript variant goes in `<Figure>/`, and every other variant in `candidates/<Figure>_<variant>/`.
- Each folder holds the PDF and PNG, `caption.txt`, `values.json`, `deps.json` and `build_manifest.json`.
- The top of the batch holds `BATCH_NOTES.txt`, which says what was rebuilt or copied and why, and lists every number that changed. It also holds `contact_sheet.png` and `batch_index.json`.
- A batch that fails stays as `<name>.partial` and is never used as the previous batch.
- After a successful batch, `sync_final_figures.py` refreshes the manuscript's final figure folder in iCloud, `Research/Projects/Enceladus_DSM/Manuscript/FinalFigures/`. It holds every main-text figure under its canonical name in `pdf/` and `png/`, with captions in `captions/`, the supporting-information figures in `supplement/pdf/` and `supplement/png/`, and a `NOTES.txt` naming each file's source. Figures 1-4 come from the live `ManuscriptFigures` round until they are ported. Run the script by hand after any change outside a batch; `--no-sync` skips it.

## How "unchanged" is decided

A figure is copied from the previous batch only if its fingerprint is equal. The fingerprint is a SHA-256 over:
- the rules file
- the figure's registry entry, with the entries of its runs
- its caption template
- every repo source file it imported
- the full content of every data file it read
- the contents of every data folder it listed or globbed
- the Python version and the current versions of the packages it imported

No size or modification-time shortcut is used. The files to hash are the
ones recorded by the previous build of the figure, through a Python audit
hook. Anything that could change that set, such as code or the registry, is
itself hashed, so a change forces a rebuild and a fresh record. The self-test
`tests/verify_build_system.py` checks each kind of change.

## Rules for figure modules (enforced by `tests/lint_figs.py`)

- No literal font sizes, colours, line widths, alpha, dpi or figure sizes. Use `figlib.style`.
- Do not use `rcParams`, `set_title`, `savefig`, `plt.figure`, `plt.subplots` or `tight_layout`. figlib makes, lays out and saves figures.
- Do not read or fit data directly (`open`, `loadtxt`, `polyfit`). Use `figlib.data` and `figlib.analysis`.
- Literals in data coordinates (ticks, limits, positions) are allowed.

The same contract is in `.claude/rules/figures.md`, which Claude Code loads
whenever a file here is edited.
