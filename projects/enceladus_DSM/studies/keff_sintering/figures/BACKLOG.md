# Figure system backlog

Ideas noticed while doing planned figure work. Each gets a date and a reason;
none is acted on until the user agrees.

- 2026-12-03 -- Figures 1-4 are still built by their old scripts. Port them
  after the Figure 6/7 decision (plan Stage 3). Figure 1 needs its hand-edited
  top panel registered as an input, checked by a reference image, and the
  pdflatex/mutool versions in the environment hash.
- 2026-12-03 -- `collapse_check.py` interpolates linearly in SSA. The synthetic
  test (`tests/test_analysis.py`) shows that this alone produces about 0.06% of
  k mismatch between runs sampled at different cadences in theta. The 0.27%
  headline should be re-quoted from `figlib.analysis.collapse` (log
  interpolation), which Stage 2 does.
