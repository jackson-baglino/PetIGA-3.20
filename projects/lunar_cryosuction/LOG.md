# LOG.md — running session log (newest first)

## 2026-12-10 — results survey, droplet analysis script, droplet-pair rerun built
- Session: 6475a664-09d3-483d-99b8-845ac7c8f19e (worked 2026-11-20/23, wrapped 2026-12-10)
- Done: type 7 v5 C1 warm dead-end resume postprocessed (ice gone 49.7 d, RUNS.md); run_health.py over all
  8 batches (type 7 v5 Pi > 0.5 in 6-33 % of steps, 7S 2-16 %); new studies/cryosuction/scripts/analyze_type1.py
  (single droplet: drift, contact-line speeds, loss rate vs a 1D attachment + diffusion estimate); closed box
  drifts cold-ward at 0.0038 um/d per K/m, the estimate is 1.3-2.6x faster than measured. CLAIMS.md created
  then removed at the user's request (no new .md files; memory updated). Droplet-pair rerun (R 150/50 um,
  60 deg, isothermal closed and saturated + G ladder) built in make_type125_inputs.py, pushed, since run
  (see 2026-12-03 entry).
- Remaining: (1) run catalog, plan agreed in chat but not built: postprocess/run_catalog.py auto-discovers
  run folders (Mac results root and Seagate), reads opts (pplib.read_opts), health (run_health.health) and
  outcomes (type_summary.summarize), caches per run by mtime, writes run_catalog.csv in the results root,
  --flag lists incomplete / under-resolved / poor-closure runs; unit tests in postprocess/tests. Awaiting
  the user's go-ahead. (2) Then interface-level extractor (v_n, chi, sigma per interface point), literature
  search for analysis methods, results review type by type, choice of talk/paper cases. (3) User has not
  reviewed the single-droplet results (analyze_type1.py output).
- Bottlenecks: none.

## 2026-12-10 — AGU deck finalized (v9, v10, final)
- Session: 78e1f097-0767-4ebb-8d8d-911450088953
- Done: deck v9 (advisor notes, top-anchored titles), v10 (slide 2 photo now Mellon et al. 2009 Fig. 2a), and
  the final deck 2026-AGU/BaglinoJackson_AGU2026_final.pptx (scratch/patch_deck_final.py): titles 0.12 in lower,
  no final periods, zoom sketch matches the Gibbs-Thomson slide, harvest movie with left side labels
  (slides/ label_col, side_labels; movies/2026-12-07_final), Conclusions card replaced by a thin rule, w(t) bar
  along the tilted neck, Mullins-Sekerka split argument in the dogbone notes (estimate, not checked against the
  runs). Drafts v3-v10 moved to 2026-AGU/previous_versions/. Last patch on the user's own save: slide 4 zoom
  lines to the moved box, Conclusions rule 1.70-6.15 in.
- Remaining: user's call: slide 10 section outline says "Motivation"; Conclusions typos; harvest movie opening
  frame shows "harvested 0.4 %"; heavier Conclusions rule if wanted. Type 2 v2 analysis still open.
- Bottlenecks: iCloud folder listings can hang; copy files to the scratchpad first.

## 2026-12-03 — type 2 v2 droplet reruns downloaded and postprocessed
- Session: 7773c314-12da-4ec7-9c31-a3cb8e3f9ee2
- Done: batch_2026-11-30__11.50.32_type2v2 (9 runs, R 150/50 um at 60 deg) downloaded by the user with
  hpcget; all 9 reached t_final. vtkOut linked to /Volumes/Seagate/lunar_ice_harvesting_vtk/<batch>/;
  run_batch_postprocess.sh 9/9 OK (porosity, ssa, mass, timestep, VTK). Group feedback: "droplet" implies
  water and "lens" implies a large segregated body; candidate names given in chat (grain-coating or
  wall ice; ice bridge or pore-filling ice; hydrate pore-habit terms, Waite et al. 2009), not yet
  verified against papers.
- Remaining: (1) analyze type 2 v2 (which droplet shrinks, vanishing times vs G* = 0.40 K/m; ice_bodies.py)
  and remake the two droplet slide movies with postprocess/slide_movie.py (driver iCloud
  2026-AGU/movies/make_slide_movies.sh). (2) Next deck iteration: the user wants the slide figures built
  with the figure-generation system just designed in enceladus_DSM (same consistency principles), and to
  apply the group's feedback. (3) Choose and verify replacement names for "droplet" and "lens". (4) Still
  open: type 7 peak-flux mismatch (7186 vs 21558 ug/m/day).
- Bottlenecks: none.

## 2026-12-03 — AGU deck v3: motivation, sharp/diffuse and Gibbs-Thomson slides
- Session: a5ef046c-0c9f-4ce5-a8e4-6417da93846b (worked 2026-11-29/30, wrapped 2026-12-03; earlier
  part of the session was ME295 assignment 5, logged under 2026-11-22 in STATUS)
- Done: talk images of icy regolith (iCloud 2026-AGU/TalkImages_IcyRegolith, SOURCES.md); 9 recent
  icy-regolith experiment papers added to Zotero (duplicates and misfiling left for the user's manual
  cleanup); motivation slides (Moon/Mars data, Johnson 2025 micro-CT) and new title subtitle; sharp vs
  diffuse interface slides with figures/interface_models/make_interface_figures.py; Gibbs-Thomson
  slide (v3 slide 4): figures/gibbs_thomson/make_ice_lens_gt_figures.py draws flat / convex / concave
  ice lenses (theta 90/120/60 through the ice, cmocean ice and balance, vapor from a Laplace solve
  with sigma = d0 chi on the interface; hatched band + red arrows show sublimation / growth), with a
  text checker (font, overlap, lines through text). Slide 4 laid out with equal 0.38 in gaps, flat
  panel first. Backups of each step in iCloud 2026-AGU/scratch/*_before_*.pptx.
- Remaining: deck work continued in session 7773c314 (v4); nothing open here. User to delete the
  scratch backups when no longer needed; Zotero cleanup (delete the 9 duplicate items, refile per the
  steps given in this session).
- Bottlenecks: rm is aliased to rm -i (use /bin/rm); python-pptx placeholder resize needs all four
  of left/top/width/height; matplotlib Annotation bounding boxes include the arrow.

## 2026-12-03 — AGU deck v4: validation movie, result movies, revisions
- Session: 7773c314-12da-4ec7-9c31-a3cb8e3f9ee2 (worked 2026-11-30, wrapped 2026-12-03)
- Done: Demmenie validation movie (tangent-start run, a = 0.289; movie_demmenie_slide.py in
  enceladus_DSM, 7.8 s, BT.709 tags, poster). postprocess/slide_movie.py (4b6d5b76): conference
  movies with BCs, dimensions and time; nine movies made by iCloud 2026-AGU/movies/make_slide_movies.sh
  (type 2 droplets iso and G 3.2, wedges theta 90/60 at 4 s, four dogbones wc 80, type 7 C1 G20 with
  collector flux). Driving-force chart v4 (bars with sketches, s defined) in
  2026-AGU/figures/driving_forces/make_driving_forces_versions.py; interface figure revised. Deck v4
  reordered (Motivation / Phase-field model / Simulation results / Conclusions); native LaTeX
  equations, Gibbs-Thomson terms labelled. A rebuild from an old backup erased the user's 14:03 edits
  (Conclusions, slides 3/6/9/13); restored from their save with only the requested changes via
  2026-AGU/scratch/patch_deck.py; build_results_slides.py retired.
- Remaining: user is making the next deck version from audience/advisor feedback. Any later deck
  edit by Claude: patch the user's latest saved file (check for ~$ lock file, diff contents first).
  Open checks: type 7 peak-flux mismatch (time-weighted 1-day peak 7186 vs plot_collector_flux.py
  21558 ug/m/day; unresolved); droplet-pair movies to be replaced by larger-droplet runs; validation
  movie font Arial vs Franklin Gothic in the others; slide 9 wraps inside "R = 20 um"; slide numbers
  skip hidden wedge theta 60 slide. Scratch leftovers _check_v4.pptx/.pdf in 2026-AGU/scratch for the
  user to delete.
- Bottlenecks: python-pptx drop-then-add needs save/reopen; PowerPoint draws underbrace labels over
  terms (use underset).

## 2026-11-13 — Slate slide template (AGU talk and defense)
- Session: ffbfac7f-55b4-489f-86d5-ae0ff9f85390
- Done: Designed a PowerPoint template for the AGU talk and later the defense.
  Concepts A-D, then four variations of B; the user chose B option 1 (burgundy
  accent, slate text, Franklin Gothic) with the frost background (#EEF2F5) from
  option 3. Built `Slate.potx` (15 layouts; official Caltech and JPL logos per
  identity.caltech.edu; autofit off), a 19-slide example deck from the
  2026-11-05 update, and `tools/update_outline.py` (uv script: draws the
  section-outline row from PowerPoint Sections, fills the Outline slide,
  numbers dividers; "_" sections excluded, "Full | Short" labels). Checked:
  validator passes; PowerPoint-measured text fit, 0 overflow in a 40-slide,
  408-box stress deck. Everything is in iCloud
  `Documents/Research/SlideTemplate/` (builder scripts in `source/`); the
  .potx is installed in PowerPoint's personal Templates folder. Nothing in
  this repository changed.
- Remaining: user to confirm Slate appears under File > New from Template >
  Personal, and to try a real figure in a figure layout. Then build the AGU
  deck on it.
- Bottlenecks: LibreOffice hangs here; renders and fit checks go through
  PowerPoint via AppleScript (scripts in SlideTemplate/source/).

## 2026-11-06/07 — simulation plan, analysis tools and tests, first production batches
- Session: be49e5a1-66f2-4f54-9dcf-073a3f0d6550
- Done: SimulationPlan_v2 (21 pp.) and AGU_SimulationPlan (4 pp., chi for
  curvature) in the iCloud SimulationProposalsSetup folder (build scripts in
  SimulationPlan_v2_build/). Built plan tools T1-T8 (ice_bodies, water_budget,
  section_flux, rhov_bc, check_open_bc in preflight, type_summary, vertical
  display, compare_velocity --at-ell/--at-r) plus figcheck.py and a spline
  snapshot loader in pplib; fixed pplib.read_opts precedence (solver.opts had
  been winning). Test suites: postprocess/tests 233, studies/cryosuction/tests
  71, preprocess/tests 28, all passing; every bug they found in the older tools
  was fixed (gt_balance temperature, meniscus_velocity split/mapped/restart,
  plot_mass weights, crossings on a node, preflight last line, ...). Closed
  plan issue 2 (0c-B1 slope 0.996-1.000x with D_v(-20 C), area-based face) and
  issue 4. Added STATUS.md (imported by CLAUDE.md, updated in wrap-up). Built
  the issue-1 fine mesh (eps 0.328 um) and all type 3-4 inputs
  (make_type34_inputs.py). Pushed. User submitted I1-fine (200k DoF/core),
  T3 (10 runs) and T4 (7 runs) at TARGET_DOFS_PER_CORE=50000. DoF/core:
  enceladus' 200k was set by its k_eff solve and 24 M-DoF multi-node meshes;
  on the 0.4-0.5 M-DoF lunar meshes, Sept runs (8-10 ranks, file timestamps,
  checked against SLURM to 2 s) ran 1.4-2.0 s/step against 4.2-7.0 s/step at
  2-3 ranks in Oct, at similar core-hours. The velocity-study README's
  "3.2 s/step at 8 ranks" is not reproduced by any record.
- Remaining:
  1. Download and post-process I1-fine, T3, T4 (RUNS.md rows): resolution.dat
     Pi, rollbacks (watch wedge om20, element aspect ~8 at its narrow end),
     s/step from the .o files (decide on a DoF/core scaling test after that;
     enceladus has submit_scaling_test.sh to adapt). I1: narrow-plug vanishing
     time vs 0c-C1 day 1 (< 5 % keeps 0.86 um). T3/T4: ice_bodies,
     water_budget, compare_velocity --at-ell / ice_bodies --at gap.
  2. Geometry builders: wall caps of a given theta (types 1, 2, first), single
     throat (5), dog-bone (6), 2 mm regolith pore with ice layout (7); then
     experiment files and the shakedown batch.
  3. User decisions open: D1-D4, D6 (assumed as the plan suggests), hypotheses.
  4. Offered, not done: fix the velocity-study README's 3.2 s/step passage
     (lunar_regolith_DSM); the full plan still uses kappa in the iCloud copy
     (the builder now writes chi; the user has edited SimulationPlan_v2.docx,
     so it was not overwritten).
- Bottlenecks: geometry builders for types 1, 2, 5, 6, 7; wall time of the
  180-day type-4 runs.

## 2026-11-05/06 — cryosuction stage 0b/0c, model-freeze-v2
- Session: 99675a49-73a2-42ba-ab59-ef7bd012f37d
- Done: analyzed stage 0b (v1): the do-nothing open-face phi BC is ill-posed
  (film 1.66 eps); crashes came from under-resolution plus the soft CFL and the
  shared +-0.05 guard. xi fixed at Moure & Fu values (no sweeps, no pre-solve).
  Ported the enceladus safeguards and tagged lunar_cryosuction/model-freeze-v2
  (physics band [-0.01, 1.01], solver guard [-0.01, 1.05], enforced
  interface-CFL rollback, dphimax 0.05, reservoir-face watch, 2 tau_sub
  start-up window for the resolution checker; gates in
  studies/cryosuction/verification/verify_safeguards.sh and verify_resolution.sh).
  All experiments use -phi_open_bc 0. Started the run ledger
  studies/cryosuction/RUNS.md. Stage 0c (v2, 5 runs) all completed clean:
  B1 harvests all ice in 2.3 days; C3/C4 change the harvest rate 1.25x/0.84x,
  matching rho_vs at the ice face (sublimation cooling 0.017 K matters);
  C2 shows shielding. Added studies/cryosuction/scripts/tgrad_envelope.py
  (temperature gradient vs suction: cold-trapping length l_T).
- Remaining (next session: the user presents the conference and manuscript
  simulation plan):
  1. Throat resolution: narrow-plug / open-side cap phases at Pi ~ 1 on the
     0.86 um meshes. Add an eps argument to
     preprocess/build_geometry_two_throat.py (EPS constant at line 118), then
     a 1-day eps-convergence pair at eps 0.328 um (comp_eps --Lx 8.5e-4
     --Ly 1.6e-4 --Rave 1.5e-5 --T0 -20 --alpha 1e-2 --vn 1.95e-9) against 0c-C1.
  2. B1 series law: compare with compare_velocity.py (rough fit: slope 1.15x
     1D diffusion, intercept ~0.5 beta0/sigma).
  3. Plan rules: every experiment carries -phi_open_bc 0 and keeps ice off
     the open face; -rhovfix_lo is a fraction of rho_vs(temp0), not of the
     local face T; no nucleation, so seed ice where deposition is expected;
     thermal BC must be stated per run; eps check at both T extremes once
     dT across the domain > ~1 K.
  4. Minor: -t_final 0 with output hangs; vapor_movie.py piles tracers at x = 0.
  5. Five local commits not yet pushed (ask first).
- Bottlenecks: refined throat mesh is ~7x the DOFs (~12,700 steps for 5 days).

## 2026-11-04 — project created from lunar_regolith_DSM
- Session: b7a604f2-0658-4583-934e-c4bd21b9422b (run from lunar_regolith_DSM)
- Done: froze the two-phase lunar model at tag `lunar_cryosuction/model-freeze-v1`
  (147a49f0); copied the solver side here (6ebaab34); renamed binary, main
  file, run scripts, venv and results paths (52e7ba16); pinned igakit to
  upstream commit 92ee0975, the code venv_lunar runs; added FREEZE.md and
  scripts/check_freeze.sh (edec892c); project CLAUDE.md, README, memory,
  settings and wrap-up skill.
- Remaining: push to origin (user's call), then pull, build and create
  venv_cryosuction on the HPC; plan the first paper-2 study.
- Bottlenecks: none.
