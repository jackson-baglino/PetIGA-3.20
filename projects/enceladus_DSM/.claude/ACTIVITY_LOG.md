## 2026-12-16 — Public snow CT data; Bouvet et al. 2022 sample history

- Session: 2db79d02-9300-4c6f-b88b-ec4784f04fac
- Done: Q&A only, no code changes. Krol & Loewe 2016 (J. Glaciol.) has no public data release found. Public time-lapse CT of dry snow metamorphism: Dick et al. 2026 ESSD, PANGAEA doi:10.1594/PANGAEA.992556 (20 runs, -3 to -17 C, 0-100 K/m, 8.5 um, 7 d); Hagenmuller et al. PANGAEA doi:10.1594/PANGAEA.904568 (dust-laden snow). Not downloaded.
- Done: Read Bouvet et al. 2022 (JAMES, doi:10.1029/2022MS002998) in full from Zotero. It is a mean-curvature-flow simulation at -2 C (no settling, no vapor diffusion) run on four existing CT images; k_eff was computed on simulated images and rose 0.078->0.081 (recent snow) and 0.37->0.42 W/m/K (dense depth hoar). Source snows were already aged: Dumont et al. 2021 "recent" snow stored 3 wk at -20 C + 3 d at -10 C; others had 8-21 d of gradient metamorphism; Calonne 2014 snow collected 22 Feb 2011, 2 wk at -20 C, 24 h re-sintering. No source gives time since snowfall.
- Done: Discussed the user's explanation (early neck growth not captured). Refinement offered: k_eff is scale invariant, so self-similar coarsening leaves it unchanged; the rise comes from neck/grain ratio growth early on. Missing settling is a second confound in Bouvet's setup.
- Remaining: Optional test the user may pick: in one tangent-start k_eff run, split the k_eff rise before/after the time when normalized SSA matches Bouvet's starting images. Coleou 2001 / Calonne 2012 (dense depth-hoar source) not read.
- Bottlenecks: no pdftotext/poppler on this machine; Zotero .zotero-ft-cache files used instead.

---

## 2026-12-16 — Final figure folder in iCloud

- New `studies/keff_sintering/figures/sync_final_figures.py`: copies all seven main-text figures to iCloud `Research/Projects/Enceladus_DSM/Manuscript/FinalFigures/` (`pdf/`, `png/`, `captions/`, NOTES.txt with sources). Figures 5-7 from the newest batch, Figures 1-4 from ManuscriptFigures/v6_2026-10-20 until ported. Only files it wrote before are replaced or removed.
- Supporting-information figures (14 files from ManuscriptFigures/supplement, identical to their study-folder sources) added under supplement/pdf and supplement/png. master_curve still normalizes at theta_r = 30; collapse_check and dtmax_check use the old after-11-tau_sub window; not regenerated.
- New supplementary figure from the advisor's sketch (figs/figS_temperature.py): five 0.275 packings, initial and 30 d at -5 C and -40 C, in two versions (shared or per-temperature supersaturation scale). Batch EnceladusDSMFigures_2026-12-16; the sync copies it to supplement/ once the user picks a version. Answered why Figure 6(d) now shows a plateau (axis range, not normalization) and why the exponent is -0.788 not -0.80 (free intercept, plus pooling offsets).
- User chose the shared color bar version of the temperature supplement figure; it is now in FinalFigures/supplement (pdf, png, caption), batch EnceladusDSMFigures_2026-12-16_2.
- `build_batch.py` runs it after every real batch (not the self-test; `--no-sync` to skip). Self-test passes; every copied PDF matches its source byte for byte.

---

## 2026-12-10 — Figures 6 and 7 chosen; fit window for the state law

- Figure 6 for the manuscript: option D with the last two panels swapped (SSA against theta, then k_eff against SSA); new registry variant `6D_swapped`.
- Figure 7 for the manuscript: the user's arrangement at theta_r = 0, every sample shown, power law fitted only for theta >= 30 (neck curvature resolved), free intercept; `figlib.analysis.state_law` gained `theta_fit`, with four new tests (all pass). Common exponent -0.788.
- Batch at /Volumes/Seagate/enceladus_DSM/EnceladusDSMFigures_2026-12-10/; earlier variants' values unchanged. Commit 371576c8.
- Later the same day: Figure 6 normalized at the opening frame (the user dropped theta_r = 30 everywhere; Figures 1-4 never used it). Independent exponent check from raw files (tests/crosscheck_exponent.py) and a separate code review found no numerical errors; fixed the panel (c) level line drawn past the fitted porosities and the caption's run count. Batch EnceladusDSMFigures_2026-12-10_2.
- Remaining: freeze Figures 6 and 7 once the user approves; port Figures 1-4 (plan Stage 3).

---

## 2026-12-04 — Figure 6 option D, Figure 7 chosen, slide deck of all options

- Session: 2e666bbf-be4e-4f06-a37e-2b7d34f49075
- Done: added Figure 6 option D (current design plus an SSA/SSA_r vs time panel, figs/fig6.py) and made the theta_r = 30 porosity arrangement the manuscript Figure 7 without instant numbers (commit 555e670c). Batch 3 at /Volumes/Seagate/enceladus_DSM/EnceladusDSMFigures_2026-12-03_3/.
- Done: fixed the over-rebuild found in batch 3; the registry and rules files are no longer recorded as whole-file inputs, so each figure depends only on its own registry entry (commit 0dae1ffe, self-test 14/14).
- Done: weekly-update deck with every Figure 6 and 7 option on the Slate template, iCloud Research/Updates/WeeklyUpdates/2026-12-04/BaglinoJackson_Update_2026-12-04.pptx (19 slides, built by source/build_deck.py there; text fit checked, all slides viewed).
- Remaining: user picks the Figure 6 option (A, B, C or D), then plan Stage 3 (registry manuscript variant for Figure6, freeze Figures 6 and 7, port Figures 1-4, update MANUSCRIPT_PLAN.md and figures/README.md, retire collect_manuscript_figures.py). Plan in ~/.claude/plans/pasted-content-id-3396-there-are-flickering-sky.md.
- Remaining: optional neck-curvature check (smallest radius of curvature on the phi = 0.5 contour of stored frames bracketing theta about 30) before the theta = 30 interface-width argument goes into the manuscript. Send the movie agent the figure-system file list if the user names it. The next batch rebuilds everything once because runner.py changed.
- Bottlenecks: cp/mv aliased to -i hung two shell calls (use command cp -f); python-pptx is not in venv_enceladus (use uv run --with python-pptx).

---

## 2026-12-03 — Figure build system; Figure 6 and 7 candidates

- Planned with the user and a three-round critic review (plan in ~/.claude/plans/pasted-content-id-3396-there-are-flickering-sky.md): one rules file, a registry of runs per figure (local and HPC dirs), a shared library, thin per-figure modules, and a batch builder that copies unchanged figures by content fingerprint.
- Built it in studies/keff_sintering/figures/ (figure_rules.toml, figure_registry.json, figlib/, figs/, captions/, build_figures.py, build_batch.py, tests/). Self-test of change detection 13/13, analysis unit tests pass, lint clean. Added ruff + report-only hook and .claude/rules/figures.md, copied from lunar.
- Ported Figures 5, 6 and 7. Baselines reproduce v6. Candidates 6A/6B/6C and 7A/7B at theta_r 0, 2.8, 30 plus a local-exponent diagnostic are in /Volumes/Seagate/enceladus_DSM/EnceladusDSMFigures_2026-12-03_2/candidates/.
- Results: the temperature collapse holds over the full record (0.272%); the state-law exponent depends on theta_r (-1.46/-1.19/-0.80) because the local exponent only settles after theta about 30.
- Waiting on the user and advisor to choose Figures 6 and 7 (plan Stage 3); Figures 1-4 not ported yet.

---

## 2026-11-19 — Intuition for the homogenization t vectors

- Read Calonne 2011/2014/2019 and Auriault 2009 (ch. 4, heat conduction; the bilaminate example) for how they describe the corrector t. Calonne 2014 is the only one with a physical gloss ("fluctuations of the temperature field induced by a macroscopic gradient").
- Checked the picture on the master run's saved t_x (corrector/, step 29 and 238): ice carries on average 0.29 G at 0 d and 0.50 G at 30 d, air 2.3 G and 2.0 G; t_x falls about 0.9 um per um inside grains (grains nearly isothermal). Read-only; nothing committed besides this entry.

---

## 2026-11-18 — Figure 1(b) snapshot-spacing variants

- The -20 C master run (phi 0.325, seed 1702) saved only 0/10/19/30 d, so a log-spaced strip cannot come from it alone. The same packing at -40/-30/-10/-5 C fills the missing ages via the tau_sub time rescaling; checked on the phase field (matched ages differ in 0.01-0.06 % of pixels vs ~2 % between -20 C frames).
- New `studies/keff_sintering/figures/fig1_strip_variants.py`: seven `Figure1_mechanisms_aggregate_v8_<name>` copies (current, log5, log4, log5_best, window, outline, long) over the untouched v5 panel (a), plus contact sheet `Figure1_v8_variants.png`, in the Seagate campaign's `compare/figure_samples/`. User picked `log5` (0/1.3/3.9/10/30 d): it is now Figure 1 in the live `ManuscriptFigures/v6_2026-10-20/` on the Seagate drive. The collector's data path was moved from `~/SimulationResults/HPC_results` to `/Volumes/Seagate/enceladus_DSM`.

---

## 2026-11-01 — /init: commands and architecture in CLAUDE.md

- Added the standard header, a Commands section (make, check_ic_types.sh, run script, postprocess, venv, verification drivers) and an Architecture section (opts layering, solver flow, AppCtx, in-line k_eff, sibling project, run folder staging, HPC) to CLAUDE.md.
- Corrected the branch note (single main branch) and flagged that the lunar shared files are no longer byte-identical.

---

## 2026-10-27 — Wrap-up: manuscript review design paused

- Session: 8ded93c7-dad8-457a-b0fd-18014ad28e91
- Done: manuscript-review workflow designed (workflows/manuscript-review/, revision 2, 7 agent roles, flowchart rendered with lunar_regolith_DSM/scripts/flowchart/render_flowchart.py); wrap-up skill copied to .claude/skills/wrap-up.
- Remaining: user is revisiting the lunar literature-review calibration (C0) and may drop it in favor of a small check on full-text reading. When back: (1) ask what was decided and revise C0 in WORKFLOW.md §5 to match; (2) go through the 8 open decisions in §9; (3) get the newest manuscript zip; (4) design critique, then build. Files: workflows/manuscript-review/WORKFLOW.md, flowchart.json (regenerated by a script in the old job's tmp folder; edit the JSON directly next time).
- Bottlenecks: hunspell has no en_US dictionary installed; the shared acquire/prepare scripts are not built in either project.

---

## 2026-10-26 — Manuscript review workflow designed

- Wrote workflows/manuscript-review/WORKFLOW.md (revision 1) and its flowchart, following the lunar workflow template: citation fact check, citation practice, terminology, repetition, then American English copyedit; clean-room agents; nothing built yet.
- Revision 2: cut agent roles from 10 to 7 (removed the attribution paraphraser, merged the term grouper into the term judge, dropped the copy checker and the second copyeditor pass); stages renumbered.

---

## 2026-10-24 — Outline: Discussion, Conclusion and appendices per paragraph

- New draft (zip of 10-24, Literature/BaglinoJackson_DSM_manuscript (1).zip) diffed against 10-21: Sections 3-4 rewritten, Discussion only two typo fixes, Conclusion and appendices still empty.
- manuscript_outline_new.tex (untracked; backup in the session scratchpad): Discussion, Conclusion and a new Appendices section rebuilt as one entry per paragraph (message, a few points with the draft corrections, citations, example paragraph), at the user's request.
- Numbers recomputed from the campaign tables: k_eff rise 16-17.5% from theta 30 to ~330 at phi <= 0.375 (SSA -18%); SSA/SSA_r linear in ln theta (R^2 >= 0.988, all 100 runs); k_eff,r/k_ice = 1.370 exp(-5.01 phi); state-law scatter 0.3% rms per packing, 1.1% about the common exponent; -40 C runs not in the fit.
- Corrections found: Lambda (not D_v) changes 20% from -40 to -5 C (D_v 29%); anisotropy explanation in the outline conflicts with RECORD.md; Bouvet et al. 2022 (isothermal k_eff follows density) must be addressed; Kaempfer & Plapp validated against hole migration, not bubbles.

---

## 2026-10-24 — Figure 6(c) against SSA

- `fig_keff_collapse.py`: panel (c) now plots k_eff/k_eff,r against SSA/SSA_r instead of theta (new `--c-vs ssa|theta`, default ssa); writes `Figure6_keff_collapse_v2`, the original stays. The dotted theta_r line in (c) sits at SSA/SSA_r = 1.
- Collector: the live v6 folder now takes Figure 6 `_v2`; folder refreshed.

---

## 2026-10-21 — Outline re-synced to the 10-21 Section 3

- New draft (zip of 10-21) installed in Literature/manuscript/; the previous one kept as manuscript_2026-10-16/ (gitignore now covers Literature/manuscript_*/).
- Outline Section 3 opening: alpha_c values belong in the opening only; 3.1 and 3.2 repeat them, and 3.2's "vapor-limited" sentence now contradicts the opening (F2). The 1/3 law is Kingery's, not Demmenie's (Demmenie p.3 quoted); snippet for the opening. Section 2.2 note: wrong appendix ref, Delta-beta table ref, mixed limits, d0 typo.
- The draft's Tables/tables.tex is the intermediate T_K version, not the final T + T_0 one.
- Checked: Molaro data are their Table B1 (0-78 min; our CSV matches), Fig 11 only images 0/57 min; alpha_c range sources K&P 2009 p.6, Braun 2024 p.12, Bouvet 2022 p.7; grain-pair BCs Dirichlet T and rho_v on outer walls, natural on axis and mirror plane, aggregates periodic. All added to outline with snippets.

---

## 2026-10-20 (night) — Outline re-synced to the 10-20 manuscript, Sections 3 onward

- Unzipped Literature/BaglinoJackson_DSM_manuscript.zip (10-20) to scratch and diffed it against the 10-15 draft. From Section 3 on the real changes are few: Section 3 opening rewritten, aggregate announcement moved to a new Section 4 opening, tau_sub equation moved into 2.2, Table 3 placed after 2.3, headings 2.4/2.5 removed, Appendix C ("Model Scaling Parameters") added empty. Sections 3.1, 3.2, 4.x and all of 5 are word for word the 10-15 text.
- manuscript_outline_new.tex (untracked, backup in scratchpad): status table, "done in 10-20" paragraph, work list items 4-5; Section 3 opening bullets marked written/rewritten; new Section 4 opening paragraph with corrections; Limitations bullet on the pre-made Molaro neck; build-check and recurring-corrections lists (Table 2, Figure 2 now cited; Table 3 and Appendix C not).
- Key flag: the 10-20 zip already holds the new Figure 4, but Section 3.2 text and caption still say 100 h, a = 0.21, t = 0 frame. Added Section 3.2 bullets for the 1 h opening (first-hour check: (1.6/150.6)^0.289 = 0.27 = 16.8/61.2), the fit-window = drawn-curve point, "theory" being a fixed-exponent fit, and caption bullets for Figs 3 (full-range sigma bar, curves stop at last data) and 4 (amp bar, blue below-0 arrow).
- Appendix: proposal that Appendix C and Section 5.2 share one scaling argument (open question for the user).
- Not touched: Sections 1-2 and caption bullets for Figs 1, 2, 5-7 beyond the general sigma-scale bullet.

---

## 2026-10-20 (evening) — Newest ManuscriptFigures folder is the live one

- collect_manuscript_figures.py: the last ITERATIONS entry (now v6_2026-10-20) is rewritten in place on every run; older ones stay frozen. v6 now holds the Fig 4 that opens at 1 h (PDF, PNG, NOTES). Removed the redundant v7 entry (its folder is left for the user to prune).
- Rule: after changing any manuscript figure, rebuild its script and rerun the collector; a new version = new ITERATIONS entry + new folder.

---

## 2026-10-20 (later) — Figure 4 opens on the first resolved sample (v7)

- Samples 0 (t = 0) and 1 (1.3 s) are not drawn: the next output is at 1.04 h, so the line across that gap was not a measurement. The curve and instant 1 now start at sample 2 (1 h, w = 16.8 um); real time kept on the axis so the fit's t0 is unchanged. New `fig_demmenie.py --start-sample N`.
- That snapshot has 3,050 of 17.5 M pore cells slightly below sigma = 0 (min -0.66e-4, in the neck crevice), which had broken the amp bar. Bar stays 0..max, with a blue "below 0" extension (--sig-amp with smin < 0).
- Built Figure4_saturated_neck_growth_v4_amp_fit_s2 (a = 0.289 unchanged); iteration v7_2026-10-20 in ManuscriptFigures.

---

## 2026-10-20 — Figure 4 fitted lines restored (v6)

- Bug: in fig_demmenie.py the --sig-amp colorbar tick list reused the name `tk`, which is also the fit window, so the two fit curves were drawn over 0-0.24 s and never appeared (legend entries only). Renamed to `sig_ticks`.
- Rebuilt as Figure4_saturated_neck_growth_v4_amp_fit (free a = 0.289, one-third rms 2.57 %); panel (a) and colour bars unchanged from v5.
- collect_manuscript_figures.py: new iteration v6_2026-10-20 (= v5 with the new Fig 4), written to HPC_results/.../ManuscriptFigures/v6_2026-10-20/.

---

## 2026-10-20 — K_eff of the diffuse form; manuscript files untracked

- Outline: new entry defining K_eff for the diffuse cell problem (the draft defines it only in sharp two-subdomain form, Eq. 10): steps, direction-by-direction form matching keff_cell.c, symmetry and Voigt/Reuss bounds, notation fixes, snippet. Example paragraphs for the time-scale paragraph and the Nicoli tensor-law credit added on 10-16.
- .gitignore: outlines, MANUSCRIPT_PLAN.md, tables.tex and studies/**/manuscript/ untracked (user); files kept locally, figure/table scripts still tracked.

---

## 2026-10-18 — JPL poster figure resized to the 11.38 x 13.4 in box

- Test figures were 11.0 in wide and 3-9 in tall with 12-15 pt type, small against the box and the 18 pt body text.
- poster_jpl_2026.py: new --font-scale (type sizes) and --plot-h (height of the two plots in option1_stacked).
- Built option1_stacked_T-5_T-20 at 11.38 x 10.44 in (--width-in 11.38 --font-scale 1.25 --plot-h 3.7) into iCloud 2026-JPLPRD/test_figures_box_11.38x13.4/; about 3 in left for caption and bullets.
- Drafted caption and bullets from the 10-15 manuscript (in the reply, not in a file).
- Box holds equations, bullets and captions too, so the 10.4 in stacked figure is too tall: built option1/option2_compact at 11.38 x 5.90 in (--compact-snap-in 2.0, --font-scale 1.25); compact plot margin now scales with --font-scale.
- compact_four (11.38 x 5.17 in): option1_compact's grid at the left, then a 2 x 2 block of square plots (time, SSA | SSA-law dots, level vs porosity) with one porosity key under the colour bars. panel_time now spreads the curve-end temperature labels apart so none overlap (affects every figure that uses it).
- compact_four: panel letters (a)-(e); porosities now one purple hue, dark to light (PHI_COL), so they cannot be mistaken for the orange/blue warm/cold runs. Poster figure only, deliberately not the manuscript palette. Now 11.38 x 5.32 in.
- compact_four porosity palette: purple replaced by five tints of the poster's own header navy (#253761, sampled from poster.png), so it matches the poster and stays apart from the bright -20 C blue.
- four_with_grid (11.38 x 7.96 in): six microstructures (2 temperatures x 3 instants, transposed so they stand tall) at the left, the four plots at the right. State-law dots now copy manuscript Fig 7 exactly (15 measured samples per run, even in log SSA; packings drawn from the farthest exponent to the nearest; fit last). figure_placement_box.pptx has all five figures at the box position.
- New poster figure curves_four (option7_four_plots, 11.38 x 8.10 in): k_eff vs time and vs SSA for -5/-20 C, plus the SSA law as manuscript Fig 7(b) dots (coloured by porosity, widest spread drawn first, fit last) and Fig 7(c) level vs porosity. Level fit reproduces 1.370 exp(-5.01 phi); exponent -0.798.
- Slide deck draft from the manuscript: 14 slides built on the group-update theme (JPL/Caltech layouts, Aptos) as BaglinoJackson_GroupUpdate_manuscript_draft.pptx in GroupUpdates/2026-10-19 (the user's own deck untouched). Cropped manuscript panels in slide_figures/ with crops.py and build_deck.py; speaker notes list sources and open checks. Saved the poster caption/bullets as 2026-JPLPRD/poster_figure_caption_and_bullets.md.
- Installed LibreOffice (brew cask, auto-update/cleanup disabled) to render decks; checked it converts the group-update deck. Outline for the 10-19 group update given in the reply; deck not modified.

---

## 2026-10-16 — Outline: why small alpha_c gives t^(1/3); scope is rounded grains

- Section 3.2 + Appendix B: attachment- vs gas-diffusion-limited neck growth (x^3 vs x^5), Kingery/Blackford/Hobbs & Mason sources; Bouvet 2024 grain-scale vs neck-scale reconciliation.
- Discussion 5.1: the argument condensed to a two-sentence snippet for the manuscript (user request).
- Intro 5: Demmenie bullet rewritten; fresh-snow claim declined (neither study used snow; our aggregates are discs) and replaced by a rounded-grain scope item (Kaempfer & Schneebeli 2007).
- Table 1: added M_sub = eps/(3 tau_sub) and alpha_sub = a1 eps rho_ice/(d0 rho_vs tau_sub), taken from the solver; Eq. (1a) used both undefined.
- Table 1 note b: P_vs is Wexler (1977) Eq. 54 (verified on the PDF; solver k_j are his Table 2 values rounded, +0.05% in P_vs); ASHRAE attribution removed, the six k_j listed.
- Temperature back to deg C (user: easier for results). Table 1 and outline use T in deg C and T_K = T + 273.15 only in Wexler, D_v, beta_sub and d0; drops T_0 = 273.15 K, which clashed with T_0 as run temperature in Tables 2-4.
- User writes T + T_0 (T_0 = 273.15 K), not T_K: Table 1 and outline switched; run temperature in Tables 2-4 renamed T_0 -> T so T_0 has one meaning.
- Thin-interface check (user asked if Delta-beta needs isothermal conditions): no; Karma-Rappel/K&P Eq. 39 needs one field with equal diffusivity in both phases. K&P never derived it for snow (dimensional scaling only, p.8-9); Moure & Fu p.6 agree. Outline entry + snippet: Delta-beta is an estimate; matters only for the Molaro pairs (23%).
- Outline: reverted to 'under certain conditions' (user) with a note mapping K&P's conditions to comp_eps.py's four eps bounds; Delta-beta size moved to Discussion 5.1. Neck ODE: removing the 23% adds ~5% to -20 C growth (41% -> ~43%); -5 C has the same ratio, so it is a minor contributor.

---

## 2026-10-16 — Figure round v5 (Figs 2 and 3 finalised)

- Fig 3 Molaro: the full-range sigma bar is final. New --trim-to-data stops every simulation curve on the sample nearest its series' last data point (78 / 48 min) in the neck and shrinkage panels.
- Fig 4 saturated, final (fig_demmenie.py --v4 --sig-amp --sig-gamma 3): sigma on cmocean amp from 0 (white) to the max, with explicit ticks 0, 0.1, 0.15, 0.2, max. The user wants sigma = 0 always visible on the bar, so the earlier min..max versions (balance gamma 3, _v4_lin) were dropped from the v5 folder.
- Fig 1 v5: --band-side -5 7 puts molecules on both sides of the arrow, and --label-shift 2.3 0.8 puts "Vapor Transport" just under the arrow's lowest point, ending about 3 pt short of the vertical axis (label x 149.1-214.3 before the shift; axis at 219.6). Shifts of -42 and -28 were tried first; the user wanted it at the arrow's apex.
- Fig 2: the v4 two-colour map is final. Fig 7: the all-phi variant dropped.
- Collector: new v5_2026-10-16 folder. Existing iteration folders are never rewritten (the user prunes them) unless --rebuild is given. An "omit" key drops a figure from a round.

---

## 2026-10-16 — Figure round v4; ManuscriptFigures split into per-iteration folders

- Fig 1 v4: fig1_v2_edit.py --arrow-band S K R. Molecules ride on the arrow's own trajectory (shifted sideways, mostly to the grain side because the label sits under the arrow) and are blended to start on the grain surface and end on the neck. They crowd where they leave and where they reattach. Built with 10 streams x 14 at r 0.7 pt (53 molecules), grey outline.
- Fig 2 v4: (c) T field on a sequential map, since T is in [0, 1]. bluered (two colours, the canonical choice) and amp (one hue) are both built.
- Fig 3 Molaro v4: back to the original balance map and its clipping, with v2 labels and I-bars. Proposal _v4_fullrange: an asinh sigma bar over the pore's own min .. max (-26.8 .. +0.28), which shows the far field's undersaturation gradient as well as the neck.
- collect_manuscript_figures.py now writes one folder per iteration (v1_2026-10-15_original, v2_2026-10-15, v3_2026-10-16, v4_2026-10-16). Each holds all of Figs 1-7 under canonical names, plus the offered alternatives and a NOTES.txt. The loose top-level copies were removed.

---

## 2026-10-16 — Figure follow-ups as _v3 copies

- Fig 1 v3a / v3b: fig1_v2_edit.py --pathway S K R draws a band of molecules. S streams leave the small grain's lower surface, cross the pore, and land on the neck, with K molecules on each (9x8 at r 0.7 pt, 12x10 at r 0.55). --gray-outline draws the grain outline grey, so the black w(t) I-bar stands out.
- Fig 2 v3: panel (c) T field without the isotherms (too busy), in RdYlBu_r, which reads as temperature and looks unlike (d)'s thermal map.
- Fig 3 Molaro v3: v2 labels and I-bars, the original balance map, and sigma below the bar's lower bound (-0.28e-4) drawn grey (#9a9a9a), including the colorbar triangle. The user preferred the original map to v2's cropped one.

---

## 2026-10-15 — Advisor-meeting figure edits as _v2 copies

- Every edit writes a separate *_v2 file. The originals are untouched. All copies are collected into ManuscriptFigures/.
- Fig 1 dot variants (--dots N R --suffix): A 16 dots at r 0.95 pt, B 24 at 0.75, C 34 at 0.6, each with about N/3 deposited in the pore just under the neck. The w(t) I-bar shows the full width, which matches Molaro (neck size = width; relative size = width / grain diameter).
- Fig 1: new fig1_v2_edit.py edits the hand-edited PDF through Inkscape's SVG. The w(t) arrow is now an I-bar across the full neck (w is the full waist width). Blue molecule dots follow the vapor arrow and gather at the neck. The arrow is 3.7 pt shorter so it clears the bar.
- Fig 2 (--v2): the (b) scale bar is now bottom right, in the ice. Panel (c) shows T = x + t_x scaled by |grad T| L, with isotherms, in place of t_x.
- Fig 3 Molaro (--v2): legend says "simulation" and "Data from Molaro et al. (2019)". I-bars mark w(t) on both sections, from neck_width.csv. The sigma map is balance cropped to 0.18-0.82, so the clipped far field is mid blue, not navy. Built with the -5 C corr_on run, which matches the current figure.
- Fig 4 saturated (--v2): legend says "simulation" and "theory, C(t+t0)^1/3". An I-bar marks w(t) at 150 h only, because w = 0 at 0 h.
- Fig 7 (--v2): panel (b) is now a scatter plot of 15 measured samples per run, evenly spaced in log SSA. The user chose (b) over (c), whose points are already dots.

---

## 2026-10-15 — Outline re-synced to the current draft

- The merged outline had kept the 10-14 bullets for the Introduction and Section 2.1; rewrote them against the 10-15 (second upload) draft: done items marked, only open items kept, literature evidence and suggested text moved into the body, top section cut to a ranked index.
- Updated status table, work list, build check (draft compiles clean, 25 pp) and .bib notes; recorded the tangent-start run (a = 0.289) and flagged Sections 3.2/5.1/Appendix B for rewriting.
- Added Literature/review/tools/outline_stale_check.py (flags bullets whose quoted draft text is gone).

---

## 2026-10-15 — Tangent-start runs processed; Figure 4 rebuilt

- Saturated (Demmenie-conditions) pair from tangent contact, 150 h: a = 0.289 free, 1/m = 0.290 Kuczynski, 0.289 -> 0.277 with later window starts; no trapped pocket; grain radius +0.08 %. Inside Demmenie 0.26-0.33; the pre-necked 0.21 was the initial condition. Recorded in studies/molaro_2019/demmenie/README.md.
- Figure 4 regenerated from this run with fig_demmenie.py (unchanged script) and copied to ManuscriptFigures/.
- Molaro -20 C tangent pilot (10 min): an enclosed air pocket forms at r = 3.3 um by t = 60 s, then deepens (min phi 0.26 -> 0.09) and drifts toward the axis (r = 1.2 um at 600 s). This is the 2026-08-19 artifact again, at half the eps. Neck width 19.9 um at 600 s (below the 22.2 um floor; Molaro's first width 32.8 um not reached). Cost 5.2 h / $12 for 257 steps (73 s/step, ~100 KSP its/step), 3.5x the estimate: the full 120-min run would be ~60 h / ~$140 and exceed its 48 h limit. Full run NOT submitted.
- JPL poster option 1: new two-seed variant (porosity 0.325, -20 C, seeds 1702 vs 1701, other 3 seeds grey) via poster_jpl_2026.py --seed-pairs; written to the iCloud test_figures/option1_ssa_collapse/ as *_seed1702_seed1701_T-20.

---

## 2026-10-15 — Merged literature check of the 10-15 draft (manuscript_outline_new.tex)

- Unzipped the 10-15 manuscript into Literature/manuscript (previous draft kept, gitignored, for diffing).
- Reviewers A/B/C each wrote manuscript_outline_new_{A,B,C}.tex from their notes (fresh short-lived agents, ~140-210k tokens each vs 75-100M in phase 1).
- Three coordinator comparison passes produced studies/keff_sintering/manuscript_outline_new.tex: ranked findings F1-F12 with page evidence and voice-matched suggested text; every quote re-verified against the PDFs.
- Key findings: gap must be stated against Bouvet 2022; alpha_c=1e-3 is attachment- not diffusion-limited; surface diffusion does not explain the -20 C shortfall; exponent sources wrong (Hobbs & Mason give 1/5); Calonne 2011 REV is 2.5-5.5 mm; Eq. (11d) missing a gradient.
- Corrected the REV memory note (it carried the 1-2 mm claim).

---

## 2026-10-15 — Literature library + multi-agent fact-check (paused); token audit

- Built Literature/papers (111 PDFs from the Zotero export) with MANIFEST.md and page-marked text copies; PDFs/text gitignored.
- Collection check (review/CHECK_COLLECTION.md): replaced the wrong Libbrecht & Rickerby 2013 attachment; text layer drops minus signs, mu and x in many PDFs; bib fixes listed (Byrne DOI, Flin venue, page ranges).
- Three reviewers read the library and drafted claims tables (A, C) before reading was stopped on request; no outline_new files or cross-check yet.
- Token audit (review/TOKEN_AUDIT.md): reviewers used 97% of ~272M tokens; long-lived readers at ~400k context/call and triplicate reading are the bottlenecks; stub notes for uncited papers are not full reads.
- Next: get the user's updated manuscript before any outline update; redesign as per-paper extractors + three verdict-only reviewers.

---

## 2026-10-14 — Second review of the Introduction; figure captions reviewed

- Reviewed the 2026-10-14 Overleaf upload (only the Introduction changed; later line numbers moved up by 16, and the outline's references were shifted to match). Rewrote the eight Introduction entries from a fresh read, adding [add] bullets for material discussed earlier but missing from the draft: snow-conductivity literature (Calonne 2011/2014, Schneebeli & Sokratov 2004), why SSA (Matzl, Gallet, Proksch), why conductivity matters on Enceladus (Byrne 2024; Choukroun fallout rates), classical neck-growth exponents, what Molaro and Demmenie measured, isothermal-metamorphism observations (Kaempfer & Schneebeli 2007, Löwe 2011), the temperature-rescaling result and the scope statement.
- New correctness points: Moure & Fu (2024) is a wet-snow model, cited as a DSM model; Choukroun et al. cited for vapor dominance though they relate their activation energy to surface diffusion; the closing claim "weakly dependent on porosity" undersells a threefold change in level.
- Added a "Figure captions" section after Section 6 checked against the rendered figures: Figure 1 art labels R(t) while the caption says w(t); sigma scales are relative to flat ice and clipped (Molaro far field is 100x off-scale; Figure 4 pore red because the far field is the grains' Gibbs-Thomson value 2.4e-5); Figure 6 caption 0.31 vs colorbar 0.34e-4; Figure 7(b) shows only phi <= 0.375; phi_i vs phi; which run each image shows.

---

## 2026-10-13 (late) — Paragraph-by-paragraph review of the manuscript in the outline

- Read every paragraph of the 2026-10-13 source for correctness, wording and length. The outline now has a numbered entry per paragraph (subject, lines, one-line overview) with tagged bullets: [correct], [wording], [trim], [add]. Covers the front matter through Section 5.2, paragraph 4; later paragraphs are not drafted and keep the content-plan form.
- New correctness points found in this pass: the latent-heat sentence has sublimation and desublimation reversed; K_eff is described as obtained by integrating the PDE; the relaxation period is called "the first day" at every temperature; "Wilson-Frenkel" is probably Hertz-Knudsen; Libbrecht (2017) is a review; "sealed cryostage" and "78 minutes" against Molaro's own text; the Section 3 opening still announces Section 4; porosity listed among properties changed by metamorphism.
- Corrected an earlier statement of mine in the outline: alpha_c is not a pure time rescaling. It sets tau_sub and also Lambda = L*/R, so a larger alpha_c brings gas diffusion in and changes the path.

---

## 2026-10-13 (night) — New Overleaf upload checked; outline brought up to date

- Compiled the project uploaded at 16:58: no overfull boxes, no undefined citations or references. Only two harmless font warnings remain (10.5 pt headings); `\RequirePackage{fix-cm}` before `\documentclass` removes them (tested).
- The draft has adopted the outline's section structure; 2.4, 2.5, 5.3-5.6, the Conclusion and two appendices are headings only; 5.1 has three drafted paragraphs and 5.2 one begun. The old Discussion notes are gone from the source.
- `studies/keff_sintering/manuscript_outline.tex/.pdf`: status and line numbers updated; a work list in order; a "runs pending" section; Section 5.1 plans rewritten against the drafted text (two sentences still attribute the shortfall to surface diffusion; "by 41 % and 170 %" misstates the numbers; delta-beta ratios); the low exponent now attributed provisionally to the pre-made neck, pending the tangent-start run; the Molaro comparison framed by the size of its driving force; what the two manuscript appendices should hold.

---

## 2026-10-13 (evening) — Tangent-start saturated run prepared (not submitted)

- New inputs for a second Demmenie-conditions run that starts from grains just touching: `inputs/geometry/molaro/molaro_2D_L222x188um_eps0.12um_axisym_T-20eq_R84um_tangent_mirror.opts`, `inputs/experiment/molaro/molaro_T-20_hsat_150h_a1e-3_dirichlet_mirror.opts`, batch `studies/molaro_2019/batches/demmenie_tangent_T-20.txt`. Identical to the 2026-10-06 run except the initial condition, 150 h instead of 100, and alpha_c0 = 1.0023e-3 so that beta_sub + dbeta (term now always on) equals the earlier run's beta.
- Why: the pre-necked run's exponent depends on the assumed contact time (0.21 with a free fit, 0.28 with the 16 h the Gibbs-Thomson law gives). Expectation from the August tangent run: about 0.28 over the resolved window.
- 24 h limit requested (estimate 6-8 h, $7-9). The user submits.
- Both tangent-start runs set to dtmax = 2 tau_sub at the user's instruction (217.8 s for the saturated pair, 2.68 s for Molaro -20 C via a new experiment file `..._dt2tau.opts`). Corrected cost: per-step cost falls with smaller steps (100 / 190 / 650 core-s per step per million DoF at 5 / 22 / 49 tau_sub), so 2 tau_sub costs about 3x the 30 s run for Molaro ($35-40), not the $60-200 I first said; the saturated run about $15.
- Also prepared, at the user's request: the Molaro -20 C pair from tangent contact (`inputs/geometry/molaro/molaro_2D_L450x225um_eps0.12um_axisym_T-20pair_tangent_dom2.opts`, batch `studies/molaro_2019/batches/molaro_tangent_T-20.txt`), with the manuscript run's own experiment file so only the initial condition differs. Known risk recorded in the header: tangent starts at alpha_c = 0.1 trapped a void at the neck on 2026-08-19 (coarser eps). Cost correction: neither Molaro run used dtmax = 2 tau_sub (they ran at 30 s and about 16 s, i.e. 22 and 49 tau_sub); my estimates of $13 and of $40-75 for alpha_c = 0.8 assumed 9.4 s per step and 2 tau_sub and were wrong. At 2 tau_sub these runs would cost $60-200.
- Earlier today: alpha_c sensitivity from the one-equation neck model (0.8 buys 41 -> 51-75 % at -20 C, lowers the saturated exponent to 0.16, worsens -5 C); latent heat ruled out from the run's temperature field.

---

## 2026-10-13 (later) — Surface diffusion in Molaro's model, checked properly

- `studies/molaro_2019/sa81_mechanisms/`: Molaro's surface-diffusion and vapor terms implemented as printed. At their -20 C necks surface diffusion is below 1 % of their vapor term; their vapor term (alpha = 1, no gas diffusion) alone gives the measured rate. Surface diffusion dominates only below a neck radius of about 4 um. Figure 10 reproduced in shape only: the vapor current matches, the surface current is about 100x theirs early.
- Outline, Discussion 5.1: the shortfall is no longer attributed to surface diffusion; candidates listed without choosing.
- Latent heat checked in the Molaro -20 C run (read from the snapshots): the grain pair sits 5.2 mK below the wall temperature, uniform to 0.005 mK; the neck is warmer than the grain surface by 0.0005-0.002 mK against a capillary driving force equivalent to 2-3 mK. Latent heat does not explain the rate shortfall. Manuscript Eq. (1b) prints the mixture density where the solver (correctly) uses rho_ice; noted in the outline.
- Outline reworked around the two separate mismatches (user request): the -20 C rate is a matter of vapor supply, the saturated exponent a matter of resolving a small neck with a diffuse interface (Gibbs-Thomson prediction 0.29 for the same run). New appendix with the equations, parameters and tables of both calculations. The two time scales tau_sub (interface relaxation, length eps) and tau_R (grain-scale, length R) are distinguished explicitly in Section 2.2.
- `studies/keff_sintering/mixing_laws/`: geometric-mean rule against the simulated k_eff (porosity dependence matches for phi <= 0.375, level does not).

---

## 2026-10-13 — Formal write-up of the time-temperature scaling relation

- `studies/keff_sintering/temperature_scaling/time_temperature_scaling.tex/.pdf` (2 pages; a 9-page first version was cut at the user's request, it is in git history at ee431727): the sharp-interface problem, scales, substitution, and Q(t; T) = Q^(t/tau(T); Lambda(T)), tau = (1+delta) R^2 rho_ice^2 sqrt(2 pi kB T/m) / (alpha_c gamma rho_vs), shift factor a_T = sqrt(T/T_ref) rho_vs(T_ref)/rho_vs(T), activation energy L_sub M_w - R T/2 = 50 kJ/mol. Replaces the shorter note of 10-12.
- `check_groups.py` evaluates every scale and group and asserts the closed form of tau and the tau_sub of Table 2.
- Found while checking: with xi_v = 1e-3 the vapor mass in the interface balance is rho_vs/(xi_v rho_ice), up to 4e-3, not 1e-6; still negligible, now listed.

---

## 2026-10-13 — Heat-flow movie for the JPL poster day

- Added `postprocess/make_heatflow_movie.py`: ice | heat flow per unit gradient, with a k_eff timeline; needs the corrector fields from a k_eff replay (`-keff_write_corrector 1`).
- User ran the replay locally on seed 1701 at -20 C (44 snapshots); movie saved to the 2026-JPLPRD conference folder.
- First movie was 1920x1080 but each field panel was only 708 px (field drawn at half resolution), so it looked soft. Defaults are now 3840x2160 and stride 1: panels are 1416 px. Rebuilt the movie.

- Poster figures: where the same numbered instant of the warm and cold runs falls on one point (instant 1), the marker ring is now half red, half blue (`pair_markers` in `poster_jpl_2026.py`); rebuilt the option 1 and option 2 figures.
- Figure 1: user removed the surface diffusion label and arrow in the assembled PDF; re-rendered the PNG from it at 600 dpi and copied both to `figure_samples/` (the collector's source) and `Figures2/Figure1__SinteringMechanisms/`. The Inkscape panel (a) source still has the label.
---

## 2026-10-13 — JPL poster day test figures

- New studies/keff_sintering/figures/poster_jpl_2026.py: candidate figures for
  the 11.38 x 12.81 in modelling box (Arial, poster sizes, words on the axes).
  Two temperatures of the same packing (seed 1702, phi 0.325) boxed in bold
  colours that match their curves; k_eff/k_0 vs time (fans out) and vs
  SSA/SSA_0 (one curve); option 2 swaps in the state law (k ~ SSA^-0.80,
  15 packings). Stacked, compact and piece layouts, pairs -5/-20 and -5/-40.
- Output: iCloud Conferences/2026-JPLPRD/test_figures/ (24 files + README).
- fig_methods_homogenization.py --panel: one panel's image on its own.

---

## 2026-10-12 — Outline rewritten as a content plan

- `studies/keff_sintering/manuscript_outline.tex/.pdf` now says what each paragraph should contain, with the numbers, instead of listing differences from the draft (user request). Checked against the draft of 2026-10-12: temperature table and saturated-pair paragraph are in.
- The draft's Discussion and Conclusion are treated as notes written for the earlier model: only literature points are drawn from them, each marked to verify; none of their statements about results is carried over.
- Decisions and findings from the sessions of 2026-09-08 to 2026-10-12 are folded in: the 75 % ceiling of the vapor route against Molaro, the exponent comparison, the 2D percolation test, the tensor-law credit and verification, the eps-dependence of the first day, notation and citation rules.
- Suggested citations added under each paragraph, with the key in the user's .bib; most come from the old Discussion. Matched by title only, so each is marked to check against the paper.
- `studies/molaro_2019/exponents/`: the two final Molaro runs refitted like the saturated run (after 11 tau_sub): a = 0.135 at -20 C and 0.147 at -5 C; Molaro's -20 C data 0.23 +- 0.03; their -5 C series (3 points) has no exponent. Confirmed from the staged options that both runs use the nominal vapor diffusivity.
- The clock is tau_sub (user decision); tau_R is dropped from the outline.
- Percolation test on the 25 production packings (`studies/keff_sintering/percolation/`): the ice spans the periodic cell in both directions in every packing from 10 d on; the pore never does. The draft's sentence that the ice is disconnected horizontally at high porosity does not hold; outline corrected.
- `studies/molaro_2019/demmenie/interface_width_estimate.py`: the saturated run's excess over the Gibbs-Thomson prediction scales with band/fillet; removing it would give an exponent of 0.27 at eps/2 and 0.29 at eps/4. An estimate from one run, not a test.
- High-porosity diagnosis (`studies/keff_sintering/percolation/directional_exponents.py`, `weakest_section.py`): the power law holds along the deposition direction to porosity 0.425 (p -0.79 to -0.86) and fails across it (-0.70, -0.60, -0.48 from 0.375 on); k_xx/k_yy falls 1.02 to 0.66. The departure in Figure 7(d) is anisotropy of the packing, not a broken ice network.
- Saturated pair, exponent by start time: 0.215 (2 h) to 0.236 (71 h) against a predicted 0.29; the velocity matches by 71 h but the exponent is not recovered within the run. The eps/2 estimate of 0.27 is an upper estimate.
- `studies/keff_sintering/temperature_scaling/`: the isothermal model written in dimensionless form. Time scale tau = R^2 beta/d0 carries rho_vs (29x from -40 to -5 C); the one group left, L*/R with L* = D_v sqrt(2 pi m/kB T)/alpha_c, changes 20 %. Neglected groups sized (vapor storage 1e-8, latent heat 2.5e-3 at most). `check_groups.py` reproduces tau_sub = 7822 s at -20 C. `gt_velocity/`: working plot of the Gibbs-Thomson velocity against temperature.
- One correction to the saturated-pair paragraph flagged: alpha_c = 1e-3 makes growth attachment-limited, not vapor-transport-limited.

---

## 2026-10-11 — Outline rechecked against the 27-page draft

- `studies/keff_sintering/manuscript_outline.tex/.pdf` rewritten against the draft the user added on 2026-10-11: every paragraph listed by the draft's line numbers, with what is in place, missing, wrong, or can be cut; where each figure and table goes; a cut list for the first half (about 45 lines and four equations); results the data support that the text leaves out; a twelve-paragraph plan for the Discussion.
- Compiled the Overleaf project from `Literature/BaglinoJackson_DSM_manuscript.zip`: 561 overfull warnings traced to the AGU class's ragged-right setting (24 pt margin, 2 em of slack) and to seven figures 170 mm wide in a 139.7 mm text block; fix verified on a copy (0 overfull). 19 undefined citation keys mapped to the keys in the .bib. Findings, the fix and the new descriptive section titles are in the outline. Loose `manuscript_draft_v2.*` files in `Literature/` removed at the user's request (identical to the zip).
- `tables.tex`: `\TableCompact` now sets its size with `\fontsize{8}{10}`; the AGU class's draft-mode `\footnotesize` forces a 20 pt line spacing, which had left every table double-spaced and Table 2 taller than the page. Checked by compiling the Overleaf project: Table 2 takes half a page.
- `collect_manuscript_figures.py` now also copies `tables.tex` into the ManuscriptFigures folder, so one folder holds everything the manuscript takes in (the iCloud copy of the tables dated from 6 October).
- Figure 7 caption drafted for the user; time arrow in (b) restyled; fitted line in (c) extended across all porosities.

---

## 2026-10-11 — Porosity colours: six distinct hues with the fitted line

- Figure 7 had black for porosity 0.275 and black dashed for the fitted power law; the user asked that they differ, then that no two blues be used either.
- `CMAP["phi"]` in `postprocess/compare_keff.py` is now blue, vermilion, green, purple, olive yellow (0.275 to 0.475); black is kept for fitted and reference lines. Smallest pairwise OKLab distance among the six: 18.7 normal vision, 10.3 deuteranope, 12.2 protanope.
- Figure 7(b): the SSA axis no longer runs backwards (SSA increases to the right, as elsewhere); a grey, slightly bowed arrow parallel to the fitted line marks the direction of increasing time. The user chose between this and plotting 1 - SSA/SSA_r; the second would have meant changing the other SSA axes too.
- Figure 7(c): the fitted level line now spans every porosity, as the line in (d) does; it is still fitted to porosity <= 0.375 only, and the two highest porosities fall below it.
- Rebuilt `Figure7_state_law` and `Figure7_state_law_allphi` and the other porosity-coloured working plots; ManuscriptFigures folder refreshed.

---

## 2026-10-07 — k_eff matrix complete (125 runs); Demmenie run measured

- Fetched and checked stages 3r and 3f: all 49 clean, seed 1902 at -40 C ran
  through. Rebuilt the production view, health check, stage summary, porosity
  summaries, collapse, kink and cadence checks, state-law fit and plot matrix.
- Results unchanged by the extra seeds: collapse within 0.27 %, exponent -0.80,
  level 1.370 exp(-5.01 phi). Rise table now has five packings per cell.
- Demmenie-conditions run: exponent 0.19-0.23, below the expected 0.29-0.30;
  logged as unexplained in studies/molaro_2019/TODO.md.
- run_postprocess.sh now picks a Python that has numpy and skips step plots
  on k_eff replays. Figures 4 and 5 swapped (gallery first).
- Manuscript figures rebuilt into LOC/Figures2 because the iCloud folder was
  not writable from the session.

---

## 2026-10-06 — Figure renumbering, methods figure complete, one tables file

- Manuscript figure folders renumbered to the planned order (2 homogenization
  method, 3 Molaro, 4 k_eff evolution, 5 gallery, 6 state law, 7 timescales);
  `fig3_keff_collapse.py` renamed `fig4_keff_collapse.py`.
- Methods figure filled in from the user's local corrector replay of the master
  run (first use of `-keff_write_corrector`; files read back correctly).
- Timescale map: Choukroun label moved inside the axes.
- Figure 1 samples: `fig1_aggregate_strip.py`, `fig1_setting.py`.
- Tables merged into `tables/tables.tex` (one command per table) with a new
  material-properties table; the two per-study files removed.

---

## 2026-10-06 — Manuscript argument, first-pass closure, literature read

- Read Molaro (2019) and Choukroun (2020) in Literature/. Choukroun's
  activation energy (24 kJ/mol, surface diffusion) is half our clock's
  (48 kJ/mol, vapour): flagged for a literature review before any claim that
  surface diffusion is negligible at 180 K.
- master_curve/fit_master.py: k_iso = 1.37 k_ice exp(-5.0 phi) (theta/30)^0.066
  for phi <= 0.375; connectivity (z) does not set the rate there.
- TODO.md: agreed claims and Enceladus framing; analysis tasks; an Optional
  section (alpha_c, eps 0.5 um, phi 0.225); vacuum-pore k_eff parked with its
  timing command.
- phi_summary.py gains ssa_by_phi.png. Porosity ordering of the rise checked:
  0.275 and 0.325 tie; the off-(-20 C) columns share three packings.

---

## 2026-10-06 — 3c/3d/3e and eps x2 analysed; guards; redo + 3f + Demmenie queued

- 62 new runs processed: per-run plots, cadence (111 MATCH), health, summary,
  paired overlays (compare/matrix), porosity figures at every T, snapshot PNGs
  for all 114 runs.
- Collapse holds at every porosity (collapse_check.py): k at matched SSA within
  0.27%, rate within 4% of the tau_sub ratio.
- eps x2: late-time rate identical from day 8; rise-from-day-1 +9.3 points at
  2 um (width-dependent early transient). eps_sensitivity/README.md.
- kink_check.py: corners 10-13% on the six every-5-steps 3a runs, 1-2% on
  every-step runs (the x1.33 dt ramp), 0.1% at -40 C with the cap.
- Found: 3c was submitted twice (27 runs ran twice; one overlap); 3 cold jobs
  hung to the time limit, one run (phi 0.425 seed 1902, -40 C) has no data.
- Added: queue guard in submit_batch.sh, 30-min stall watchdog in the job,
  supersede_runs.sh, batch3r_redo.txt (9 runs). Cold time limit 3 h -> 4 h.
- Demmenie mirror run re-verified (h = 1 + 2 d0/R) and released for submission.

---

## 2026-10-04 — 3a, 3b and the convergence study analysed

- dtmax pair PASS (2 vs 1.09 tau_sub, same packing): <= 0.21% in SSA(t), 0.13% in k(t).
- All 53 runs: tables complete, cadence MATCH, health clean (1-2 bound
  rollbacks retried in 9 runs). -5 C collapse 0.04%. Round cost $164.
- Convergence: rise 27.2% (L/R 40) vs 27.9% (L/R 80); absolute k within SE;
  gate effect not significant. README in rve_convergence/.
- 3b: rise falls with phi above 0.325; k_xx/k_yy reverses (0.64 at 0.475)
  against the contact fabric; chord lengths isotropic (chord_anisotropy.py).
- Found: final-step rollback ends runs up to 0.25 d early (TODO); fetch_stage
  multi-stage; stage_summary.py; snapshot figures for the 3 full runs.

---

## 2026-10-03 — First 3a-rerun results (3 of 8)

- 1601/1701 at -20, 1701 at -40: all 30 d, health clean, cadence MATCH;
  2 tau_sub gave 232 steps (vs 368) and $2.48 per -20 run. T collapse 0.06%;
  time ratio vs tau ratio unchanged from the 1.09 runs. Plots: per run,
  compare/batch3a, snapshot figure for 1701 -20.
- Fixed: production manifest never listed its runs (grep under pipefail ended
  the script); stage file now copied too.
- -keff_freq 5 -> 1 for 3b on: 3 samples across the first-day rise at 2 tau_sub.
  predict_cadence.py now reads each run's cadence from its SLURM log.

---

## 2026-10-02 — Envelope neck ODE; -bc_mirror; saturated Demmenie run prepared

- studies/molaro_2019/envelope_ode/: one-equation vapour neck model calibrated on the Fig. 2 run (c = 0.275), validated on mesh_pair. The Molaro -20 C rate needs alpha_c ~0.3-1 even saturated, so 0.1 is the literature-limited tuning choice. Data a = 0.20 is the saturated diffusion-limited value.
- Solver: new -bc_mirror <faces> keeps symmetry planes zero-flux under the Dirichlet wall flags. neck_width.py --mirror-x0 (auto in run_batch_measure.sh).
- Prepared (not submitted) the alpha_c = 1e-3, h = 1 + 2 d0/R one-grain mirror run (~$9, predicted a ~0.30). studies/molaro_2019/TODO.md started.

---

## 2026-10-02 — Thomas run withdrawn; exponent comparison instead

- Confirmed the manuscript Molaro finals use alpha_c = 0.1 (solver logs); the Thomas sizing at 1e-3 was wrong. At 0.1 the 184 h window costs far over $15, so no Thomas run.
- README section 4 is now an exponent table: model at calibrated Molaro humidity a = 0.139/0.147 (d_free), saturated model 0.283, Molaro data 0.20, Thomas 0.33-0.40; Demmenie saturation argument; size_runs.py removed.

---

## 2026-10-02 — Historical sintering narrowed to Thomas (relaxed)

- Dropped Kingery and the strict Thomas arm; README now specifies only the relaxed Thomas run (eps 0.266 um, 2811x767, ~2.8k steps, ~$5/arm).
- Fitted Thomas data to t^a (analysis/fit_power_law.py); documented that Thomas gives no direct saturation data (no grain sizes, no scale bar in Fig. 2) and recommended h = 1.00 sealed + Dirichlet arms.

---

## 2026-10-02 — Kingery / Thomas sintering replication plan

- New `studies/historical_sintering/`: located the two-sphere experiments behind Molaro (2019) Fig. 8(b,c) in Kingery (1960) and Thomas et al. (1994), digitised the missing Kingery points, plotted both series.
- Sized the runs (eps from the neck floor at the first data point, dtmax = 2 tau_sub): Kingery < $1; Thomas strict ~$300-800 (24M nodes, ~30k steps), relaxed at point 3 ~$5. Hobbs & Mason dropped (paywalled).

---

## 2026-10-02 — 3a rerun follows dtmax = 2 tau_sub

- dtmax raised to 2 tau_sub (other session, 5068ff8). Pending 3a jobs read
  inputs/ at start, so they would have silently run at 2 tau_sub under a
  1.09 manifest: cancel and resubmit.
- Sampling cost of 2 tau_sub from batch-2 every-step data (stride 2): k(SSA)
  interpolation error 0.01-0.02% -> 0.03-0.18%, still 7x under the smallest
  real kink; steps after 11 tau_sub ~halve, samples ~165 -> ~120 at -20 C.
- 3a gains gated seed301 at -20 C, a paired dtmax check against the first
  shakedown's 1.09 run (moved out of batch_rve). Time limits retuned for
  2 tau_sub: -5 12 h, -10 8 h, -20 4 h, -30/-40 3 h.

---

## 2026-10-02 — dtmax = 2 tau_sub adopted everywhere

- On the three-case dtmax ladder (2 tau_sub within 0.1 % of 0.8 in growth,
  sintering and ripening), Jackson chose 2 tau_sub across both projects.
- snow_T*_30d.opts: 1.09 -> 2 tau_sub; generate_study_opts.py DTMAX_OVER_TAU
  1.09 -> 2.0. RECORD.md entry added with the caveats: earlier runs used
  1.09, the ladder was not run on a packing, and the step-based early k_eff
  cadence (-keff_freq 5) now samples about half as often in time.
- Molaro and sinter validation experiment files left as run.

---

## 2026-10-01 (later) — Per-step Newton/Krylov logging: solver_evo.dat

- Monitor() now writes solver_evo.dat beside SSA_evo.dat: step, t, dt, Newton
  iterations, Krylov iterations, Krylov per Newton, step rejections. It
  differences TS's own running totals (TSGetSNESIterations /
  TSGetKSPIterations / TSGetStepRejections), so no solver work is added.
  Compiles; not yet exercised in a run.
- Purpose: decide from data whether non-dimensionalising or a looser -dtmax
  is worth it before the meshes get large.
- Same change made in lunar_regolith_DSM. Appends on a resume and skips the
  resumed step, as SSA_evo.dat does. Queued jobs are unaffected until the next
  build on the HPC.

---

## 2026-10-01 — Campaign record for writing (RECORD.md)

- New studies/keff_sintering/RECORD.md: every finished task/run with HPC and
  local dirs and a one-sentence result, plus the planned stages. Linked from
  TODO.md and CLAUDE.md; to be updated whenever a task finishes.
- Found rev64 seeds 2-4 already downloaded locally (LOC/GPS/rev64/).
- 3a rerun submitted by user (commit d7452d5).

---

## 2026-10-01 — Production packings rebuilt ungated (option B); node cap

- User chose option B: `inputs/packings/keff_LR40/` rebuilt with only the
  y-seam and percolation gates (homogeneity gates off, as in the convergence
  set), seeds 1601-2005, all 25 on their base seed. z_band at phi 0.325 is
  3.46 (gated 3.32, ungated convergence 3.48). phi 0.475 now percolates in xy
  in 4 of 5.
- Gated build moved to `inputs/packings/keff_LR40_gated/`; only its 5
  phi 0.325 -20 C opts kept, run in `batch_rve.txt` to measure the gate effect.
- 125 new opts (generator verified byte-identical on the old set); stage
  files remapped; `batch_rve.txt` drops the rve L/R 40 seeds (production
  1701-1705 are now the same recipe) and adds gated 301-305.
- `MAX_NODES_PER_JOB=6` in alloc.sh, applied in submit_batch.sh.

---

## 2026-09-30 — Scaling result, allocation 200k, convergence study set up

- Scaling test analysed (studies/keff_sintering/scaling/README.md): the
  phase-field step does not strong-scale (t = 15.6 s + 940/P core-s); the
  k_eff solve is 15-30x slower at >= 8 nodes (communication). alloc.sh set
  to 200k DoF/core (121 ranks). Follow-ups submitted by user: bracketed
  constraint at 241 ranks; 300k/400k.
- Sequential metamorphism/k_eff split judged not worth it at <= 6 nodes.
- Convergence study (supplement): 26 UNGATED packings at L/R 20-80, opts,
  batch_rve.txt, analyze_rve.py. First build confounded size with the void
  gate (z jumped at the gate switch) -> rebuilt ungated.
- Finding: the production void gate lowers coordination ~5% (3.32 vs 3.48 at
  L/R 40); decision on regenerating production packings pending.

---

## 2026-09-29 — SSA-triggered k_eff cadence

- Implemented -keff_dlnssa / -keff_dlnssa_t0_tau / -keff_max_gap_tau
  (src/keff_sample.c KeffDue; Monitor stores per-step SSA, AppCtx keeps
  tau_sub_run). Clean build, no warnings.
- Production script now passes one cadence to every run: 0.1% SSA trigger
  after 11 tau_sub, every 5 steps before, 20 tau_sub max gap; -40 C rule and
  kf labels removed.
- Chosen from batch 2's every-step data: 0.1% -> 0.02% max error, 60x below
  the smallest real kink (SSA~15300 on 3a seed 301). ~308/179/46 samples at
  -5/-20/-40 C.
- studies/keff_sintering/predict_cadence.py mirrors KeffDue; reproduces all 7
  3a schedules on the old path; --check verifies the rerun.
- Plan: scaling test -> solver benchmark -> rerun 3a -> 3b.

---

## 2026-09-29 — Batch 3a shakedown analysed

- All 7 runs: 30 d, health clean, k_eff.csv at the right cadence, 1 s opening
  frame (vapour already 97% structured), T collapse to 0.06%, k monotone in
  phi. phi 0.475 (percolates in y only): k_xx +6% vs k_yy +26%.
- Cost $195 vs $60-100: 401 ranks gave no step speed-up and a SLOWER k_eff
  solve (0.85 vs 0.49 s/it). Recommend 100k DoF/core + solver benchmark
  (studies/keff_sintering/solver_benchmark/, replay only) before 3b.
- Fixes: health_check keyed by (phi, seed, T); compare_keff/plot_keff baseline
  = 11 tau_sub, interpolated; run_batch_postprocess env overrides.
- Plots made for all 7 runs + compare/ overlays + phi 0.475 packing movie.

---

## 2026-09-29 — Seamless resume in place (Molaro -5 C timed out)

- Found that a resume in place was destructive: the solver restarted its step
  count at 0 (overwrote sol_00000.. of leg 1) and opened SSA_evo.dat for write
  (truncated leg 1's log). Fixed: TSSetStepNumber from the snapshot, output
  schedule resumed at the next due time, SSA_evo.dat appended (resumed row not
  duplicated), step-0 totals restored for the % rows.
- resume_batch.sh sets aside leg-1 output past the resume point into
  abandoned_after_step<N>_<ts>/ and adds k_eff only to runs that had it.
- verify_restart.sh rewritten: uninterrupted vs stopped+resumed-in-place must
  match row by row and file by file. Not yet run (user runs it).

---

## 2026-09-28 — Molaro -5 C arm set up; validation figure builder

- No -5 C run existed for the current model, so derived one: new geometry
  (eps 1.1465e-7 from delta_ice < 1, the -5 C grain pair 197/153 um, r = 14 um
  start, dom2) and experiment h = 0.99674 (series-resistance estimate x1.40,
  the correction measured at -20 C). Batch file studies/molaro_2019/batches/molaro_T-5.txt.
- run_batch_measure.sh now picks anchor/window/data per run from -temp.
- New postprocess/plot_molaro_validation.py: neck width vs anchored time (both
  T), -20 C mirrored sections at Molaro t = 0 / 78 min, and a combined (a)(b)
  figure, reusing plot_keff_snapshots.py helpers. Output studies/molaro_2019/manuscript/.

- Follow-up: sigma bar symmetric about 0 (k_eff rule, far field clips);
  model curves trimmed before t = 0; --instants-min (kept 0/78 min); new
  molaro_grain_shrinkage figure (D/D_0, large and small grain); --copy-to
  writes the set to the manuscript's Figure2__MolaroSinteringSimulation folder.

---

## 2026-09-28 — Snapshot figures resized for JGR Planets (170 mm)

- AGU limits: 50-170 mm wide, <= 228 mm tall, >= 8 pt text, sequential
  lowercase panel labels. --width-mm default 130 -> 170; height checked.
- Instants now circled numbers 1-4; combined figure gets (a)/(b)/(c) panel
  labels; curve panels taller (170 x 172 mm).

---

## 2026-09-28 — Snapshot figures: curved time arrow, matched letters

- SSA curves: the horizontal corner "time" arrow replaced by a curved arrow
  laid along the k_iso curve (placed by arc length, offset to the curve's
  upper side, pointing the way time runs). SSA figure's legend moved to the
  empty lower left.
- Snapshot titles now "(circled letter) t d", the same circled 8 pt bold
  letter as the curve markers (one _circled helper); leaders start above
  the titles. Time arrow moved to the middle of the curve.

---

## 2026-09-28 — Production submit script and campaign to-do list

- scripts/HPC/submit_keff_production.sh: the only submit path for manuscript
  runs; owns all options and the -40 C k_eff cadence rule; validates stage
  files (no per-run options, campaign packings/experiments, T match); refuses
  dirty or unpushed trees; writes PRODUCTION_MANIFEST.txt. Tested: dry run of
  3a clean; four kinds of bad entry rejected.
- Stage files 3a-3e now list runs only.
- studies/keff_sintering/TODO.md: staged checks, open questions, later
  stages, manuscript obligations, done list. Linked from CLAUDE.md and
  CAMPAIGN.md.

---

## 2026-09-28 — Snapshot figures: no titles, symbol-only labels

- Titles off by default (--title or any --title-* turns them on); axis
  labels cut to symbols (k_eff/k_eff,0, SSA/SSA_0); each combined curve
  panel carries its own short y label.

---

## 2026-09-28 — Combined k_eff time + SSA snapshot figure

- plot_keff_snapshots.py now also writes keff_combined_snapshots.{pdf,png}:
  three panels read top to bottom -- snapshots (a)-(d), k vs time, k vs SSA
  -- with the curves' points lettered to match; one shared y label; no
  leaders. 130 x 145 mm. (A first version with the snapshots inset on the
  time panel was replaced at the user's request.)

---

## 2026-09-28 — sigma out-of-range map for the snapshot figure

- plot_keff_snapshots.py --clip-map (off by default, not in the sweep):
  sigma_out_of_range.{pdf,png}, the four snapshots 2x2 with the same colour
  bars and a yellow outline of pore space with sigma < -v (green for > +v).
  Outlines the region, not the -v level: the clipped pixels are mostly small
  isolated pores clipped whole. This run: 18.7% of pore at 0 d, ~9-10% after.

---

## 2026-09-28 — Snapshot figure colour bars: sigma centred on 0, phi_i 0-1

- sigma bar now +-min(|min|, |max|) over the shown pores, so 0 is centred;
  only the clipped side carries an extend triangle (percentile clip removed).
- phi_i bar spans the full [0, 1] ice map.
- Figures saved with a transparent background (PNG + PDF).
- Tightened spacing (mostly vertical): 111 -> 99 mm tall at 130 mm wide.

---

## 2026-09-28 — Snapshot figure built at 130 mm with print-size type

- plot_keff_snapshots.py: --width-mm (default 130) replaces --width; the
  figure is built at final size and saved WITHOUT bbox tight so the file is
  exactly that wide. Type: 11 title / 10 labels / 9 ticks+legend / 8 minimum.
- Colour bars moved to a horizontal strip above the axes so the insets keep
  ~1 in each at this width. SSA figure back to curves (user meant no
  extrapolation, not no interpolation).

---

## 2026-09-28 — Even porosity set, deposition movie, batch 3 set up

- Packings rebuilt at phi 0.275/0.325/0.375/0.425/0.475 x 5 (user: evenly
  spaced, push toward 0.5). 0.475 built without the percolation gate (1 of 5
  spans both axes). Old 0.25/0.30/0.35/0.40 removed.
- Generator: optional route trace (no geometry change). New
  postprocess/make_deposition_movie.py replays a packing's build from its
  metadata, verified against grains.dat (max diff 5e-16 m), and renders a
  33 s movie + 4-panel storyboard. Found: seam relax moves 86 grains > 0.1 R,
  up to 1.2 R, reaching ~30% of L from the seam.
  Outputs: ~/SimulationResults/HPC_results/enceladus_DSM/GrainPackingSintering/presentation/
- Batch 3: 125 runs (5 phi x 5 T {-5,-10,-20,-30,-40} x 5 seeds), 60k/core,
  keff every 5 steps (every step at -40), 50 snapshots. Weekend runs not rerun.

---

## 2026-09-28 — Snapshot figure opens on the t >= 1 s frame; full y axis

- plot_keff_snapshots.py: curve and panel (a) start at the movies' opening
  frame (pplib.opening_step: forced t = 1 s output; 71 s on this batch), and
  everything is normalized there (k_eff,0, SSA_0). The first-day rise is drawn
  as ordinary data, unannotated. --baseline-days / --show-relaxation removed.
- y axis now runs the full height behind the insets (from 0 when the data
  keeps >= 1.3 in of height), so the snapshots read as on the plot.

---

## 2026-09-28 — Snapshot figure: insets under the curve, measured samples only

- plot_keff_snapshots.py: snapshots now inset along the bottom of the curve's
  own axes, ordered by marker x (reversed in time on the SSA figure) so the
  leaders never cross; y spine cut to the data range; letters inside markers.
- Normalization renamed subscript 0 (was "b", which read as marker b); the
  reference time/values are printed for the caption.
- IC-relaxation samples no longer drawn or labelled (--show-relaxation: grey,
  unlabelled). SSA figure plots samples as points, no joining line.
- plot_keff.load now DROPS k_eff samples with no SSA row at the same step
  instead of pairing them with the nearest-in-time row.

---

## 2026-09-28 — Production packings for the porosity campaign

- Built inputs/packings/keff_LR40/: phi 0.250/0.300/0.325/0.350/0.400 x 5,
  unique seeds (block i: 100*i + k), all gates incl. y-seam. All 25 passed on
  the first base seed; seams 0.78-1.10; solid percolates xy in all.
- Contact-fabric anisotropy grows with porosity: F_xx/F_yy 1.01 (0.25) ->
  1.14 (0.40); F_xy seed-mean ~0 at every porosity.
- make_packings.sh + check_packings.py committed (packings_summary.csv).

---

## 2026-09-28 — k_eff + microstructure snapshot manuscript figure

- New postprocess/plot_keff_snapshots.py: page-width (7.2 in) figures of
  k_eff/k_b vs time and vs SSA/SSA_b, each under 3-4 lettered snapshot panels
  (cmocean ice over re-centred balance sigma, helpers imported from
  make_neck_movie so figure and movies match). Markers + leader lines tie
  panels to the curve; leaders off on the SSA figure (time runs right to left).
- Title/axis labels overridable; --times/--steps choose snapshots; PDF + PNG.
- Hooked into run_postprocess.sh (after plot_keff, when vtkOut exists).
- Test figures: keff_T_warm_phi0.325 seed1 T-20 30d run, plots/keff/snapshots/.

---

## 2026-09-28 — Seam gate and porosity-salted seeds in the packing generator

- Evaluated the user's 3x3-superdomain idea: gravity deposition is
  directional, so y-periodicity by image-copying only moves the stitch to the
  last/first-layer join. Not adopted.
- Added --min-seam-contact (0.76, the interior-band 10th percentile) and
  packing_lib.seam_contact_ratio. 12-packing test: 11 accepted, seams
  0.76-0.99, bulk fabric unchanged. --max-tries 24 -> 128.
- RNG now salted with target porosity (user's request): seed N is independent
  across porosities; F_xy seed-mean now ~0.

---

## 2026-09-28 — RVE and anisotropy check from existing data

- New studies/rve_anisotropy/: geometry.py (contact fabric + y-seam contact
  density for all 42 packings on disk), figures.py, README with findings.
- Horizontal fabric bias F_xx/F_yy ~1.09 at every L/R, also without a y seam:
  it comes from the drop-and-roll rule, not domain size. k_xx/k_yy 1.10 +- 0.03
  (4 seeds, 30 d). packing_design README's "vertical load paths" is wrong.
- k_xy: zero seed-mean, F_xy scatter shrinks ~1/L, sign follows F_xy 5/5 -> a
  finite-sample fluctuation. k_iso is rotation-invariant.
- y seam is a genuine generator artifact: 0.65 of interior contact density
  (0.33 on pilot seeds 1 and 4); bound k_yy <= 3% low typical, 9% worst at L/R 40.
  Recommend a seam-contact gate before the porosity packings.
- Decision: L/R = 40 adequate for k_iso/SSA; report anisotropy only as a seed
  mean. Per user, no new simulations or solves.

---

## 2026-09-27 — Warm-end batch results: T is a time rescaling

- All 9 keff_T_warm runs reached 30 d. dt check vs pilot passes (k_iso to
  0.01% from day 5; rise 1->15 d within 0.4 points).
- At matched SSA k_iso is T-independent to <0.5%; runs reach a given SSA
  exactly tau_sub-ratio sooner (1.59x, 2.47x). With a common t/tau_sub
  baseline all temperatures collapse. Model property (attachment-limited),
  recorded in CAMPAIGN.md stage 3 with the consequence for stage 5.
- Cost $342 vs ~$150 predicted: k_eff every step, 50-84 s/sample (rev64: 4 s;
  cause unexplained, looks environmental). -10 C seed 1 used 23h56m of 24h.
- New postprocess/compare_keff.py: seed-mean overlays by porosity and by
  temperature, absolute and normalized (baseline at a common t/tau_sub), run
  once per batch from run_batch_postprocess.sh. Per-run k_eff plots made for
  all 9 runs.

---

## 2026-09-26 — Opening frame at t >= 1 s, k_eff plots, k_eff.csv naming fix

- Solver: `-t_out_first` (default 1 s) replaces the forced step-1 snapshot.
  Step 1 (1e-4 s) had pore vapour std/mean 1.9e-8 vs 1.8e-5 at 71 s, so the
  first movie frame still looked uniform. Only the crossing step writes, so
  resumed legs do not add a spurious frame.
- `pplib.drop_ic`/`opening_step` (shared by both movie scripts) pick the
  first snapshot in [1 s, 1 h], then step 1, then the IC; thin_snapshots and
  plan_download keep that frame.
- Bug: since tensor became the default, in-line runs wrote k_eff_tensor.csv,
  which fetch_runs/thin/plan_download/health_check/merge never read (thinning
  would have kept 4 of 78 snapshots). In-line runs now write k_eff.csv again;
  replays keep the law suffix. fetch/thin/plan_download also accept
  k_eff_tensor.csv for the 2026-09-25 batch.
- New `postprocess/plot_keff.py` (k_eff vs time, vs SSA; first day grey),
  wired into run_postprocess.sh and run_batch_postprocess.sh. Plotted for
  keff_T_warm seed 1 −20 C: k_iso +27.6% from 1 d; slope kink near 7.5 d
  with dt flat at the cap, likely a topology event (unchecked).
- Renamed local results folder temp_porosity_sweep -> keff_T_warm_phi0.325.
- plot_keff.py now writes plots/keff/absolute/ and plots/keff/normalized/:
  k/k_b and SSA/SSA_b with b = first sample at t >= 1 d (not t = 0, the
  unrelaxed IC), time as t/tau_sub from outp.txt. Grey first-day segment now
  joins the live curve and has a legend entry: it is measured data, not an
  extrapolation (368/368 samples matched to SSA rows by step).
- Allocation target 100k -> 60k DoF/core (earlier today).

---

## 2026-09-25 — Warm-end batch (−20/−15/−10 °C), cost model corrected, --out-root

- **Cost model was ~15–20× high.** The pilot's ~6650 steps at −20 °C came from
  its leg 1 running at the old flat -dtmax 200 (97% of steps at the cap); leg 2
  on the derived 1.09·τ_sub did days 15–30 in 165 steps. rev64 (derived dtmax
  throughout) did 30 d in 371 steps, 2 h 19 min at 615 ranks, ~$17. CAMPAIGN.md
  stage 2/3 costs rewritten; −10 °C no longer needs restart legs.
- New `studies/keff_sintering/batch2_T_warm.txt`: φ 0.325, seeds 1/3/4 ×
  T −20/−15/−10, k_eff every step (-keff_freq 1), -t_out_log 150. ~$150 total.
  −20 re-run rather than reused: pilot mixes two dt caps and its SSA slope
  jumps at the switch; the pairing with pilot seeds is a free dt check.
- Generated the −15 °C opts (seeds 1/3/4 + snow_T-15_h1.00_30d) with
  generate_study_opts.py; −10/−20 regenerated byte-identical.
- `submit_batch.sh --out-root DIR`: batch parent under DIR/enceladus_DSM/
  instead of $SCRATCH (fails if DIR is not writable). For paper runs.
- Porosity ceiling answered: 0.35 with margin (all seeds percolate), 0.40
  formal ceiling, T-independent.

---

## 2026-09-25 — Grain-initialization write-up for the k_eff runs

- Wrote `docs/tex/grain_initialization_keff.tex` (+ compiled PDF), a standalone
  6-page account of how the large-domain k_eff packings are initialized: the
  offline drop-and-roll deposition, roll-budget bisection, interior-window crop,
  seam heal, largest-void filling, the acceptance gates and re-seeding, the
  explicit periodic edge images in `grains.dat`, then the solver side — the
  additive clamped-tanh phase field, eps-independent tangency, the T/rho_v
  closure, Greville evaluation, and eps/mesh sizing from comp_eps.
- Motivation: the pipeline spans five files and nothing stated it end to end,
  so the load-bearing details (tangency ⇒ phi=0.5 at the grain surface for any
  eps; edge images carry the boundary-crossing conduction paths; throats
  narrower than 10.6·eps hold no pore at t=0) were only recoverable from code.
- Table of realized values (grains, filler count, porosity, Z, Z_band, roll
  budget, row count) taken from the committed `metadata.json` of all eight
  pilot_LR40 / rev_LR64 packings. Noted the inconsistent void gate across the
  REV set: seed 1 used `--max-void-ratio 2.14`, seeds 2-4 `--max-void-per-L`.
- Read-only otherwise; no simulations run.

---

## 2026-09-25 — Stage 1 result (x1.83), f-sweep, packing movie

- **Stage 1 passes.** Pilot replay under the tensor law, 8 jobs, stride 12,
  ~$5.4 each. From the 1-day baseline the ensemble goes **+15.8% (arith) ->
  +28.8% (tensor)**, a **x1.83** correction, across seeds 1/3/4.
  `k_eff(0)` on seed 1 falls 0.6312 -> 0.3695: the arithmetic law read **+71%
  high** on tangent grains. The absolute curves cross near day 10.
- Seed 2 excluded: its leg-1 job lost 30 ranks to `Slurmd could not connect IO`
  on hpc-19-16, so only its second half exists and it has no 1-day baseline.
  **That job was not a memory failure** — the ranks never launched, so the new
  memory guard would not have caught it. A shorter `--time` is the protection.
- Predictions settled: ~100 s/sample was right (83-110 measured); the tensor
  iteration penalty was NOT (1.4x on the packing, against 2.5x extrapolated
  from the cylinder benchmark).
- **f-sweep** (user's runs): 6 radii x 3 eps/R x 2 laws. The arithmetic error
  grows steeply with solid fraction (+1.9% at f=0.05 to **+38.6%** at f=0.50,
  at eps/R=0.02) while the tensor error stays **under 1%**. Off-isotropy
  <= 2.7e-9. Independent corroboration of the packing replay from unrelated
  geometry. `studies/keff_sharp_limit/disk/analyze_fsweep.py` + fsweep.png/csv.
- `-keff_replay` writes its CSV beside the run being replayed, so the replay
  batch downloaded without its results. `postprocess/keff_csv_from_log.py`
  rebuilds them from the logs; merged tensor CSVs then written into the four
  pilot run dirs so they are self-contained.
- `compare_laws.py` now takes several batch dirs and excludes runs whose first
  sample lands well after the baseline.
- **`postprocess/make_packing_movie.py`** replaces make_supersaturation_movie.py
  and imports its colour conventions from make_neck_movie (cmocean balance +
  centered_cmap, cmocean ice via ice_alpha_cmap, AsinhNorm, shared colourbar
  formatter) so packing and neck frames match on a slide. Second panel tracks
  k_eff(t) with a dot at the current frame.

---

## 2026-09-25 — Slides filled with the f-sweep and the PetIGA pilot replay

- Collected the disk f-sweep (36 runs) with collect_sweep.py -> keff_disk_sweep.csv; numbers match the other session's fsweep.csv. Loosened the phi_bar gate to 1e-4: the isolated-disk formula misses the tail cut at the cell edge (5.6e-5 at R = 400 um, eps/R = 0.04), not a solver error.
- make_figures.py: slides 3/6 now plot measured sweep data; slide 7 rebuilt from the PetIGA replay CSVs (seeds 1, 3, 4) via compare_laws' loaders, reproducing +15.8% (sd 2.3) -> +28.8% (sd 2.6) and k(0) 0.6312 -> 0.3695. Python re-widening panels moved to backup slide 7b.
- slides.md: slides 3, 6, 7 rewritten with measured numbers; first-order dipole theory under-predicts the arithmetic error at high f (+24% vs +39% at f = 0.50), stated on slide 3.

---

## 2026-09-24 — Advisor slides on the k_eff tensor law; disk f-sweep; prior art found

- `docs/keff_tensor_slides/`: slides.md (7 slides + backup derivation, IguanaTeX-ready LaTeX, talking points, Crossref-checked references), make_figures.py (half-slide panels, no equations in figures), pilot_rewiden.py (pilot seed 1 re-widened at t = 0, 1, 30 d under arithmetic / tensor / thresholded laws, python FV solver; t = 0 arithmetic reproduces the logged 0.6266).
- `studies/keff_sharp_limit/disk_sweep/`: 36-job HPC spec (R = 125-400 um, eps/R = 0.04/0.02/0.01, both laws) + collector with symmetry and phi_bar gates. Shows the arithmetic bias grows with f (first order +1.8% to +24% at production eps/R), i.e. it is not a constant offset.
- `submit_batch.sh` compute_alloc now honours per-job -Nx/-Ny/-Nz and sizes -keff_only jobs on 1 DoF/node (was sizing every job from the geometry file's 256^2).
- PRIOR ART: Nicoli, Plapp & Henry 2011 (PRE 84 046707) already derive the two diffuse-interface transport effects and the tensorial fix; Ettrich et al. 2014 apply it to heat conduction. Slides now present the tensor law as established and our contribution as the application + bias quantification + verification. tensor_conductivity_law.tex still lacks the citation.

---

## 2026-09-23 — Fix the scrambled ParaView collections; resume in place

- Diagnosed the out-of-order ParaView playback on the 2026-09-16 pilot. The
  snapshots were fine; `pf.pvd` was not. `plot_fields.py` keyed its step->time
  map on `outp.txt`, whose step column restarts at 0 on a resume, so a merged
  `outp.txt` holds steps 0..N twice with times from two parts of the run.
  Last-wins gave leg-1 snapshots leg-2 times, and leg-2 snapshots (renumbered
  by the merge to 6482..6646) fell back to the step index as a pseudo-time.
  ParaView sorts on that: the run opened at day 16.27 and closed at day 15.67.
- Map now comes from `SSA_evo.dat` (step column renumbered by the merge, time
  strictly increasing). Seed 1: 25/55 entries wrong -> 0/55.
- **Rebuilt all four pilot `pf.pvd` files** via `plot_fields.py --dir <run>`
  (existing `.vts` are skipped, only the collection is rewritten). Verified:
  55/54/55/55 entries, 0 missing, monotone, 0.000 -> 30.01/30.02/30.01/30.01 d,
  every timestep matching `SSA_evo.dat` to 1e-6. Backups of the old files are
  in the session scratchpad only.
- Science tables were never affected: `SSA_evo.dat` and `k_eff.csv` are
  strictly increasing in time on all four seeds.
- Resume now continues IN the directory it resumes (`RESUME_INTO`, wired
  through `resume_batch.sh` -> `submit_enceladus.sh` -> `run_enceladus.sh`).
  No second folder, so no later merge. Per-job artifacts stay separate inside
  it: SLURM `.o`/`.e` already carry `%j`, console output goes to
  `outp_job<id>.txt` and is appended to the cumulative `outp.txt`, and the
  cost report is written to `cost_job<id>.txt` beside the results.
- Confirmed from `$SCRATCH` that all four pilot seeds were in fact resumed
  (the four `packing_2D_pilot_..._seed{1..4}` folders, Sep 17 11:48-13:15).

---

## 2026-09-23 — k_eff campaign: replay tooling, temperature axis, CAMPAIGN.md

- Batch submitter: a test spec may now carry a third field, `geom:exp:<opts>`,
  applied to that job only. `--extra-opts` goes to every job, so it could not
  express a per-run `-keff_replay` directory. `--label` inside that field is
  consumed by the submitter and suffixes the job name and output folder, since
  batch mode names folders `<geom>__<exp>` and two laws on one run collide.
- `scripts/HPC/submit_keff_replay.sh`: recompute k_eff on pre-2026-09-23 runs
  under tensor/sharp. Scans for directories holding `sol_*.dat` rather than
  taking paths — a resumed run's later snapshots land in the single-run tree,
  not the batch parent, and all four pilot seeds were resumed. Resolves
  geom/exp from the staged `.opts`, not the directory name. `--dry-run` prints
  snapshot counts and a cost estimate: ~$35 for 2 laws x 4 pilot seeds.
- `studies/keff_sintering/coefficient_fix/`: compare_laws.py + README. The two
  committed ladders have no CONTACT, which is where the arith law did its
  damage (tangent grains, point contact, band bridges it), so the disk
  ladder's ~+8% at the pilot's eps/R is a lower bound, not an estimate.
  Reproduces the arith baseline: +19.6% rise, sd 2.1 points, n=4.
- Two bugs in `generate_study_opts.py`. The core-count column divided by a
  hardcoded 80000 while alloc.sh had moved to 100000 (advertised ~301 cores
  for a pilot that ran on 241). And `_eps_token` branched on the raw eps at
  the 1 um unit boundary, so float noise that depends on TEMPERATURE spelled
  one physical eps as both `eps1.00um` and `eps1000nm` — and the name is what
  the run scripts match on. Both fixed; regenerating the committed T-20
  geometries leaves them byte-identical.
- Generated the temperature axis: T = -40/-30/-20/-10 C x 4 pilot packings,
  30 d, alpha_c = 1e-3 constant so beta_sub0 spans 8.4x (the 2025-09 sweep
  held beta_sub0 fixed, which is what cancelled the temperature effect).
  eps = 1 um and Nx = 2829 at every T under --vn_feature.
- `CAMPAIGN.md` + `batch1_T.txt`. Batch 1 is -40 and -30 C at two seeds each,
  not three temperatures at one seed: the pilot already fixes the scatter at
  -20 C, so the cold-end scatter is what decides whether a T-difference is
  real. -10 C deferred (~16700 steps, five restart legs, more than the rest of
  the axis combined). Withdrew PLAN.md's R_feat/R_ave = 1/50 and ROADMAP.md
  Phase 2's eps-correction runs — both were sized against the arith law.
- Verified: laminate ladder re-run under tensor, all gates pass (k_11 to 4e-7,
  slope 0.00% of arith's, intercept exact). The partial run overwrote the
  committed 5-rung artifacts; restored from HEAD.

---

## 2026-09-23 — k_eff writeups rebuilt on the diffuse-interface PDE; ladders final

- Both ladders rerun on the fixed IC: planar slab exact (phi_bar = 0.5 to
  1e-11, tensor k_perp to 4e-7); disk tensor error 1.21 -> 0.006% at order
  ~2.5, phi_bar = exact diffuse value to 3e-10.
- tensor_conductivity_law.tex rewritten self-contained: sharp Calonne problem
  -> glued weak form -> diffuse (chi -> phi) -> first-order matched expansion
  -> tensor law. No layer/laminate framing (user requirement). References
  trimmed to closely related work, DOIs verified via Crossref.
  calonne_to_phasefield_equivalence.tex brought in line.

---

## 2026-09-23 — Fix periodic IC stretch; equivalence note made steady-state only

- Fixed `FillIC1D`/`FillIC2D`: on a periodic axis the index->coordinate
  denominator is mx (was mx+1 at p=2), which stretched UNIFORM/WALLS ICs by
  (N+1)/N. Evidence: laminate phi_bar - 1/2 = 0.0485/N and disk area excess
  2/N, exact across the ladders. Packings (GREVILLE) were never affected.
- Corrected the laminate README/opts/analytic text that blamed that offset on
  spline error. Disk ladder numbers predate the fix; rerun to replace them.
- Replaced sec. 7 of the equivalence note (transient/metamorphism) with the
  tensor law applied to the steady-state cell problem, plus a sec. 8 mapping
  it to the code. The user's rule: k_eff results must not justify
  metamorphism-model changes.

---

## 2026-09-23 — Tensor k_eff law verified; now the default

- Both ladders passed. Laminate: tensor k_11 exact to <=4e-7 at every rung
  (arith 59% -> 3.8% high). Disk array: arith bias matches the first-order
  prediction (slope -1.0%, no fitted constants); tensor error <= 0.075x arith,
  +0.026% at L/800, first-order coefficient -2.5% of arith's.
- `-keff_interp` now defaults to `tensor`. Pilots of 2026-09-16 used arith.
- Found: `IC_COORD_UNIFORM` on periodic meshes maps N nodes to L*i/(N+1),
  stretching benchmark geometry by (N+1)/N (disk area excess = 2/N to four
  digits). Affects ice_slab/single_ice/1D slab only; packings use GREVILLE.
  Not yet fixed -- raised with the user.
- Filled the measured results into effective_thermal_cond/docs/tensor_conductivity_law.tex.

---

## 2026-09-22 — Tensor conductivity law for k_eff (-keff_interp)

- Added `-keff_interp arith|tensor|sharp` to the in-line k_eff cell problem.
  `tensor` = arithmetic along the interface, harmonic across it
  (n = grad phi/|grad phi|): removes the O(eps) normal-flux bias of the
  arithmetic law (note sec. 5 corollary). `sharp` = k(H(phi-1/2)) cross-check.
  Default stays `arith` until the ladders pass.
- The coefficient is now a tensor in all three form callbacks
  (`src/keff_cell.c`); grad phi is stored per Gauss point only in tensor mode.
- Non-arith laws write `k_eff_<law>.csv`, so a replay into a pilot run dir
  cannot overwrite that run's in-line arith results.
- Laminate ladder: `--interp tensor` (predicted slope 0). New curved-interface
  ladder `studies/keff_sharp_limit/disk/` (disk array vs Rayleigh/Perrins),
  which exercises the tensor's off-diagonal terms the laminate cannot.
- Decided not to measure the pilot bias first: the pilots saved phi, not the
  corrector, so it needs a re-solve anyway; a tensor replay of the pilots gives
  it directly once the gates pass.
- Also: corrected the equivalence note (effective_thermal_cond) to derive the
  single corrector from Calonne's t_i/t_a pair.

---

## 2026-09-22 — Audit of unresolved_results; campaign handoff

- Audited the nine 2025-09 `unresolved_results` runs. The code that produced
  them printed no kinetics banner, so every kinetic number was recovered from
  the `src/` copy each run stages.
- Found the disqualifying bug: `beta_sub0 = 1.4e5` hardcoded at every
  temperature makes the implied `alpha_c` rise 8.4x (0.057 -> 0.48) exactly as
  `rho_vs` falls 8.0x. Their product — the sublimation flux — is constant to
  4.2% across the 20 C sweep, so the sweep's "k_eff is temperature-independent"
  result (+47.8% to +49.5%) is forced by construction. Against the anchored
  Arrhenius the implied `alpha_c` is 4.2x high at -20 C and 476x at -40 C, with
  the sign of the T-dependence reversed.
- Also recorded: p=1/C=0 linear elements (confirmed from the exact sol file
  size), h/eps = 2.00 vs the K&P rule 0.707, 4.6 elements across the 1%-99%
  band, and dtmax set from the output cadence giving median dt 6.4x tau_sub.
- What survives: mass (ice drift 0.007-0.062%, monotone in T), completion,
  L/R_ave = 44.4, and the porosity sweep as a qualitative trend (single T,
  single eps, single beta_sub0, so every bias is a common offset).
- Corrected an error in the first pass of the audit: the alpha_c band is
  1e-4..1e-1, not 1e-4..1e-3, so -20 and -25 C sit inside it. The 57-475x
  figure is the ratio to the Arrhenius value at that temperature.
- Decision: abandon the Arrhenius `alpha_c(T)`; use constant `alpha_c = 1e-3`
  at every temperature. Confirmed this costs nothing in mesh — with
  `--vn_feature` the K&P Eq.(45) bound equals `R_feat`, binding at every
  `alpha_c`, so `eps = safety*R_feat` regardless.
- Wrote `studies/keff_sintering/audit_unresolved/` (audit.py, plot_audit.py,
  README, output, figure) and `studies/keff_sintering/NEXT_SESSION_PROMPT.md`
  for the production-campaign session.

---
## 2026-09-21 — Vector figure panels for the Molaro grain pair

- Added `postprocess/manuscript_grainpair_figure.py`: builds the manuscript
  figure pieces for an axisymmetric grain-pair run as separate .pdf/.svg
  files, for assembly in Inkscape. Written because ParaView's SVG export
  rasterises the surface and is not editable.
- Panels: `xsec_<tag>` (meridional section, rho_v in the air + opaque ice),
  `ice3d_<tag>` (the phi = 0.5 surface revolved and shaded, transparent
  background), `ice3d_vapour_<tag>` (3-D body above the axis, cut section
  below, field behind both). Plus rho_v / supersaturation / phi colourbars and
  a scale bar, each in light- and dark-ink variants.
- The 3-D camera looks perpendicular to the symmetry axis: for a surface of
  revolution that is the only view where the silhouette IS the profile and the
  surface cannot occlude itself, so the render is correct without a z-buffer
  and stays vector, and the 3-D half and the cut half register exactly.
- Shading is filled bands of the Lambert+Blinn intensity, with a crevice-
  darkening term. Without the AO term the neck renders *brighter* than the
  grains: the fillet sweeps the normal through the mirror direction and spikes
  the specular exactly where the surface is most enclosed.
- Bands are nested regions painted lightest-first rather than `contourf`.
  `contourf`'s shared edges seam in vector output, and `set_edgecolor("face")`
  strokes its compound path and draws a spurious line across the figure. RDP
  on each ring took the cross-section SVG from 11 MB to 0.4 MB.
- Ran it on the T = -20 C round-2 baseline at step 62 (t* , neck 16.39 um) and
  step 236 (t* + 78 min, neck 22.99 um) -- the two times Molaro et al. measured
  at, under their own neck-size anchoring. Output in that run's
  `plots/manuscript/` with a README.
- Second pass after review: field switched from rho_v to supersaturation
  sigma = rho_v/rho_vs - 1 on cmocean `balance`, white anchored at sigma = 0.
  Only the blue arm appears, and that is the result -- the whole domain is
  undersaturated (-2.85e-3 at the wall, -0.47e-3 at the ice), so the pair is
  net sublimating over the window. Bar still runs to 0 to show it.
- Dropped the two alternative vapour bars; one quantity, one bar.
- Smoothed the rendered ice (bands 48 -> 120, theta 721 -> 1441, field grid
  3001x1501, profile tol 0.004 um) and added a light-gated rim term. The
  camera stays straight on to match Molaro's micrographs, so the rim is the
  only thing standing between a sphere and a flat disc.
- Third pass: removed the silhouette stroke from the 3-D body too, so nothing
  in these panels is outlined. Verified unstroked on white, cream and
  near-black -- the edge holds because the highlight sits inboard of the limb.
  `--outline-3d` restores it.
- Reruns now sweep the script's own earlier products from the target folder
  (`--keep-existing` opts out), restricted to its own filename patterns. A
  rerun with different `--tags` was silently leaving the old tags' panels
  behind.
- Fixed: `--nu/--nv` argparse defaults (1801/901) were overriding the
  3001/1501 the smoothing pass set on `sample()`, so the finer grid had never
  actually been used. Neck radii move 16.39 -> 16.40 and 22.99 -> 23.00 um.
- Exposed `--shade-bands`; at the default 120, `ice3d_vapour_*.svg` is ~1.9 MB.
- Removed the phi = 0.5 stroke from the 2-D cut face. That forced two knock-on
  fixes: the fill had to move off near-white (sigma peaks AT the ice, so the
  face always abuts the palest colour on the scale) to a mid tone of the ice
  ramp, and the field had to be drawn THROUGH the ice instead of masked at
  phi = 0.5 -- contourpy drops any cell with a masked corner, which left a
  ragged sliver of bare page the unstroked face could not cover.

---

## 2026-09-15 (later) — 2D packings cannot connect both phases

- Started the robust-packing design. Stage 0 landed as planned; Stages 1-2 were
  overtaken by measurements that changed the question.
- **Periodicity (done).** `-periodic 1` restored, reversing 2026-08-03. That
  change blamed periodicity for ice wrapping to the opposite wall; it was a
  packing/BC MISMATCH -- a free-edged packing under periodic BCs has no image
  for the wall grain. Geometry files now carry their own `-periodic` from the
  packing metadata (`_periodic_flag`), and x/y-only packings are refused
  outright since PetIGA has no per-axis switch. Checked at packing LOAD so
  `--dry-run` catches it.
- **The metrics were measuring the wrong things (done).** Coordination counted
  contacts within 0.02*r_min = 9.5 nm while the diffuse band is 414 nm, 44x
  wider — the reference packing is Z=3.26 at the band, not 2.03. Pore
  connectivity used 4-connectivity on both phases (impossible on a square
  lattice) and its cluster count grew with raster resolution, i.e. was not a
  property. And the sharp pore is not the usable pore: eroding by band/2 gives
  228/228/234 clusters across rasters 1024/2048/4096 — converged, hence real —
  with the largest holding 17% of the void at t=0.
- **The headline, in `studies/packing_design/`.** Porosity 0.30-0.50 x 3 seeds:
  **0 of 15 packings percolate both directions in both phases.** Raising
  porosity to buy pore connectivity costs solid connectivity instead (solid
  fails in x by 0.45, both ways by 0.50). Kesten's theorem in a real packing.
  Criticality is no escape — correlation length diverges, no REV.
- **Throat surgery abandoned, with the reasons recorded** so it is not retried:
  blind threshold made pore connectivity worse; percolation-targeted opening
  used grain-adjacency percolation, which is not pore percolation (pore nodes
  are triangle interiors); and the mover never converges (230 ambiguous throats
  became 298). Finer eps saturates at ~11% ambiguous.
- **Consequences.** Pore connectivity stops being a binary to design for and
  becomes a continuous measurement — effective vapour diffusivity from the cell
  problem k_eff already solves, with D_v*phi_a for K(phi). And k_eff anisotropy
  is a first-class result: gravity deposition builds vertical load paths, so
  solid always fails in x before y.
- Awaiting Jackson's call on the D_eff pivot before building Stage 3.

---

## 2026-09-15 — The Calonne equivalence is algebra, not a limit

- Jackson's advisor was unconvinced by Step 2 of
  `effective_thermal_cond/docs/calonne_to_phasefield_equivalence.tex`, which
  claimed only that `K(phi)` "converges to `K_star` pointwise" and then deferred
  to an uncited H-convergence result it declined to prove. The skepticism was
  well-founded: no error estimate at the finite eps we run.
- **The claim is stronger than a limit.** Because the indicator `1_{Omega_i}`
  takes only the values 0 and 1, `K_star = K_a + (K_i - K_a) 1_{Omega_i}` IS
  `K(phi)` evaluated at the sharp indicator. One constitutive law, two arguments
  — so Step 2 regularizes the GEOMETRY, never the physics. Holds for any
  interpolation with the right endpoints, which is also why interpolation choice
  can only matter through the diffuse band.
- Also defined `1_{Omega_i}`, which the note used at the pivotal step without
  ever introducing (the literal question asked).
- **Replaced the hand-waving with closed forms.** `delta K = (K_i-K_a)(phi^eps -
  1_{Omega_i})` exactly; a four-line two-sided bound from the Dirichlet minimum
  principle whose computable side uses only the corrector we already solve for;
  and the O(eps) term identified as a Gibbs surface excess. Tangential excess is
  EXACTLY zero (profile antisymmetry — hence k_parallel is eps-exact, which the
  ice-slab opts file had already noticed empirically); normal excess is
  `-eps (1/K_a - 1/K_i) ln(K_i/K_a)`. Corollary: the tensorial law
  `K_arith (I - n n) + K_harm (n n)` nulls both and is O(eps^2).
- All closed forms checked against quadrature: normal excess agrees to 12
  digits, tangential measures 4e-16, k_parallel is 1.1550000 at every rung.
- **New study `studies/keff_sharp_limit/verification/`** measuring the bias:
  analytic module, driver, gates + figure, README. Uses the existing
  `-ic_type ice_slab` + `-keff_only` path; one run gives both directions.
- Two traps the scripts are built around: resolution must scale with eps (at
  fixed resolution the ladder confounds interface bias with mesh convergence —
  the opts header's old ladder instruction had exactly this bug, now fixed), and
  the ladder must be plotted in resistivity, where the prediction is linear and
  both intercept and slope are predicted rather than fitted.
- Validated end to end on synthetic ladders since the runs are Jackson's to
  launch. **Not yet run** — the measured CSV and figure are still outstanding.
- **Second pass, same day.** Jackson flagged that the (7)->(8) collapse jumps:
  it never shows the ADDITION of the two subdomain weak forms that produces
  `K_star`, so the global test function reads as an assumption and `K_star`
  appears from nowhere. Broken into steps (a)-(g), with the outward normals kept
  distinct so the sign flip on Gamma is visible, and a remark showing the step
  reverses. `K_star` is just the name for "K_1 on one piece, K_2 on the other";
  substituting it changes nothing because it already equals each constant on its
  own subdomain.
- Also stripped all the ice from the note — none of the math depends on the
  phases — and cut the duplicated physical/corrector statements and the notation
  table. Now phases 1 and 2 with constants; the application appears once as the
  contrast ratio.
- **New finding while answering "does the transient equation need anything
  extra?"** Yes, one thing, and it is cheap to fix: `assembly.c:212` uses
  `rho(phi)*cp(phi)`, a PRODUCT of two arithmetic interpolants, hence quadratic
  in phi. `phi^2` is not antisymmetric about the interface —
  `int[sigma^2 - H]du = -1` exactly — so the storage term has a nonzero surface
  excess where conduction's tangential one is exactly zero. Each interface loses
  the heat capacity of a 0.47*eps slab of ice: ~1.9% of cell enthalpy at
  eps = 1um, ~9.3% at 5um for SSA = 2e4 /m. Interpolating the PRODUCT `rho*cp`
  affinely kills it exactly. **Not changed in code — Jackson's call.**
- Latent heat is fine in the integral (`int phi dV` is the exact phase volume by
  the same antisymmetry) but not in its placement within the band; that is the
  Karma–Rappel thin-interface regime and needs a matched asymptotic expansion,
  so it is flagged as out of scope rather than hand-waved.

---

## 2026-09-09 (later) — The neck-curve sinusoid was our measurement

- Jackson spotted a second, sinusoidal mode riding on the power law in the neck
  curves and suspected the measurement. He was right.
- **Mechanism.** `.vts` snapshots are written on a COARSER grid than the solve —
  1080x541 against 5394x2697 — so dy = 4.17e-7 m = **3.5 eps**, and
  `chord_width()` interpolated phi LINEARLY across it. The two samples
  bracketing phi = 0.5 can sit at 0.03 and 0.97, so the crossing error depends
  on where the interface falls inside the cell; a neck growing outward sweeps
  sub-cell offsets steadily, and the error comes out as a sinusoid. Correlated
  with the radial sub-cell phase at |R| = 0.66-0.88.
- **Fix: interpolate in logit(phi)** — exact, not merely higher-order, because
  the model's own profile phi = 1/(1+exp(-s/eps)) makes logit(phi) = s/eps
  LINEAR in distance. Synthetic at 3.5 eps: linear 0.127 um ptp, logit 1.6e-16.
  Real arms: fast residual down 34-58 %.
- **Tried and rejected**, recorded in the docstring: widening the axial vertex to
  a 5-point least-squares parabola. Measured no-op (0.0232 -> 0.0237 um RMS), so
  the weak axial correlation that motivated it is not that estimator. Reverted
  rather than left in as untested complexity.
- **Nothing moves.** Neck widths shift +-0.06 um, the 75 % ceiling moves 0.01 um,
  exponents move less than their own uncertainty. All round-2 numbers, figures
  and both READMEs re-derived from the fixed measurement.
- New gate `verification/verify_neck_interp.py`: analytic synthetic neck swept
  across one sub-cell period at three spacings, testing UNBIASEDNESS in the
  offset (the property that kills the oscillation) rather than just smallness.
  Keeps a copy of the old estimator so the regression cannot return silently.
  My first draft had two bugs worth remembering — a metres/microns slip, and
  moving the GRID instead of the interface, which put y[0] > 0 and broke
  chord_width()'s assumption that the axisym axis needs no interpolation.
- **Which round to keep: ROUND 2.** Round 1's raw batch is already deleted; its
  numbers survive in the committed summary.csv, which is all
  plot_tuning_ceiling.py needs. On merit round 2 wins anyway: its walls are
  calibrated on the corrected 78-min window (round 1's are 1.54x too saturated),
  its untuned arm reproduces the measured recession (-2.94 % vs -2.93 %), round
  1's better neck RMS was bought by barely losing grain, and only round 2 can
  carry the interpolation fix.
- Caveat recorded in both READMEs: the two ends of each family line in
  tuning_ceiling.png now mix interpolation conventions by +-0.06 um against a
  7.9 um deficit. Immaterial, but round-1 widths should not be quoted to better
  than ~0.1 um.

---

## 2026-09-09 — Round 2: a measured ceiling at 75 %, and the case to stop tuning

- Jackson: D_v x100 is now WORSE on the neck, and should we stop tuning given
  the model has no surface diffusion? Both reads are right, and round 2 turns
  the second one into a positive result rather than a concession.
- D_v x100 went 62.92 -> 54.55 um. Not a regression — the trade-off finally
  being paid. In round 1 it fit the neck *because* it was barely losing grain
  (-0.24 % vs -2.93 %). Made to lose the right amount, it cannot.
- The window fix worked: the untuned arm now gives -2.94 % against the -2.93 %
  target, in one Newton step.
- **THE RESULT.** Within each D_v family the two rounds differ ONLY in the
  wall, so each is a clean two-point sweep at fixed transport, and -2.93 % is a
  vertical cut through it. At that cut:
    untuned 46.05 um (41.4 %) · Dv30 56.87 um (75.3 %) · Dv100 56.88 um (75.3 %)
  **x30 and x100 land 0.01 um apart.** Factor 3.3 in effective transport buys
  nothing once the mass loss is constrained. A ceiling, not a slow approach.
- Two corroborations it is not an interpolation artefact: (1) at nominal D_v the
  neck is COMPLETELY decoupled from the wall — 46.06 vs 46.05 um across a 54 %
  change in 1-h — so the untuned 18.7 um deficit is physics, not a BC artefact;
  (2) the coupling switches on only at inflated D_v, which is the tell: the very
  thing that made the neck fit in round 1 is what makes the observables fight.
- Exponent says the SHAPE is wrong too: a = 0.235 +- 0.035 (data) vs 0.12-0.15
  (model), and D_v does not move it monotonically. A mechanism that only
  rescales the vapour flux cannot fix an exponent — the missing piece is a
  second channel, not a bigger first one.
- Flagged rather than overwrote: synthesis sec. 2's "n ~ 5 matches" uses a
  different functional form. Not directly comparable but points the other way;
  marked unresolved in the doc.
- Updated docs/molaro_validation_synthesis.md with a dated sec. 0: the "~50 %"
  in secs. 2 and 4 was measured without the shrinkage constraint and on the
  un-anchored window. 41 % untuned / 75 % ceiling supersede it. Residual is
  7.9 um at 78 min = 25 %, now the quantitative target for surface diffusion.
- Recommended AGAINST -5 C next: it tests the same exhausted model against the
  series sec. 5 argues is artefact-dominated. Suggested one optional
  confirmation arm (Dv30 at 1-h = 6.45e-04) to replace the interpolation with a
  measurement, then move to a surface-diffusion term.
- Process notes: round 1's batch has been deleted, so plot_tuning_ceiling.py
  reads the committed summary.csv files and reproduces without raw snapshots. I
  also raced Jackson's vtkOut conversion on the Dv30 arm and measured 28 of 122
  snapshots — re-ran once conversion finished. Worth checking vts count against
  sol count before measuring.

---

## 2026-09-08 (later still) — Banner rebuilt around an explicit BC table

- Jackson asked for the outp.txt parameter block to be neater and much more
  explicit about the boundary conditions.
- The old BC section was three lines and two of them could be WRONG.
  "T: Dirichlet (fixed value)" holds only without a temperature gradient: with
  one, just the faces perpendicular to it are pinned and the parallel ones stay
  insulating (otherwise a uniform T0 erases the transverse dT right where the
  grains sit). And under -axisym, y = 0 is the symmetry axis, never a
  reservoir. Neither exception was visible anywhere in the log.
- Replaced with a face x field table carrying the actual values, then a block
  explaining them: the vapour wall as h·rho_vs(T0) with its undersaturation,
  the note that the same h sets the initial pore vapour (so no t = 0 kick), and
  why the axis row is exact rather than approximate.
- The table is READ FROM A MAP recorded where the BCs are applied, not
  re-derived in the banner. Re-implementing the face-selection rules there is
  precisely how a banner drifts from the solver it claims to describe.
- **Precision bug found while doing it:** humidity printed at %.4f, so the
  D_v x100 arm's h = 0.99996 logged as "1.0000". The whole campaign signal is
  1-h ~ 1e-4. Now six places with 1-h printed beside it.
- Folded three orphan blocks that printed ABOVE the banner header into it: the
  d0_sub0 echo (already duplicated in the kinetics section), the "-beta_sub0 is
  IGNORED" notice, and the empirical-scaling warning I added earlier today. The
  latter two now sit beside the numbers they concern; the scaling warning keeps
  its colour since it changes what the model IS.
- -beta_sub0's scalars now print only when USED. Under -alpha_pointwise they
  are dead, and printing them next to live values is what once sent an
  8.7x-wrong tau_sub into a -dtmax choice.
- Added L* = D_v·beta_HK (the kinetics/transport crossover — it decides which
  physics is rate-limiting and we kept computing it by hand this week).
- Resolution now reports elements across the phi = 0.01-0.99 band rather than
  dx/eps: eps is a decay length, and counting against it is what makes a
  well-resolved interface look under-resolved.
- Output cadence states which of the three modes is live instead of printing
  knobs — -t_out_log is a COUNT and -t_interv is silently recomputed from
  -n_out, which has bitten us before.
- The gate caught its own breakage: verify_kinetics_scaling.sh parsed the old
  fixed columns. Rather than re-couple it to the new layout, it now anchors on
  the section header and takes the first field that parses as a number. A
  verification script that fails on cosmetics is worse than none.
- Values bit-identical after the rewrite (mob_sub 2.8151e-11, alph_sub
  4.5042e+05, Jacobian 5.54e-09) — confirming it is print-only. Rendered and
  checked on every branch: Dirichlet, closed/adiabatic, transverse gradient,
  periodic, pointwise and scalar kinetics.

---

## 2026-09-08 (later) — inputs/ staging, replots, and round 2 queued

- Jackson: postprocessing needs inputs/ in the output dir. Confirmed and fixed —
  and it was not only provenance. neck_width.py / grain_shrinkage.py find the
  validation series as `Path(__file__).parent.parent/"inputs/validation/..."`,
  which resolves next to *whichever copy of the script runs*. run_enceladus.sh
  staged postprocess/ but not inputs/, so the staged copies (what
  run_batch_measure.sh uses on the cluster) silently plotted the model curve
  with no data. The lookup is a soft `if cand.is_file()`, so nothing complained.
- inputs/ now staged by both run_enceladus.sh variants, minus scratch/ (70 MB of
  retired files vs ~4 MB for the rest) — same convention as postprocess/scratch.
- At batch level the snapshot was misnamed AND incomplete: `inputs_snapshot/`
  could never satisfy a lookup for `inputs/`, and the piecemeal
  solver.opts+geometry+experiment copy never included validation/. Both batch
  scripts now stage the whole tree as `inputs/`; the iterators skip `inputs` as
  well as `inputs_snapshot` so old batches still work.
- Staged inputs/ into the current batch and all four run dirs, then regenerated
  grain_shrinkage.png for each **through the run's own staged postprocess copy**
  — which also verifies the fix rather than just asserting it. All four now
  carry Molaro's grain measurements.
- ANSWERED the hum0 question: there is only one knob and it already does both.
  SetNodeFields writes rho_v = rho_vs*(hum0*phi_air + phi_ice)
  (initial_conditions.c:224); the Dirichlet value is hum0*rho_vs
  (enceladus_main.c:1075). Pore IC and wall are identical by construction, ice
  interior saturated. Jackson's instinct was right and no change was needed.
- Round 2 queued, three arms, walls from the MEASURED response rather than the
  series-resistance formula (which missed by 7-12x at high D_v vs 10 % at
  nominal — it assumes the wall is the only sink, and at high D_v the neck
  competes for the same vapour):
    untuned  0.99816 -> 0.99715 ; Dv30 0.99992 -> 0.99928 ; Dv100 0.99996 -> 0.99923
- Arm 1 is RE-RUN, not carried over: at the old h its apparent -2.92 % bullseye
  was the full-run number, so it matched neither observable for two different
  reasons. Leaving it there would have made the baseline look wrong by artefact.
- The M_0 x5 arm is dropped (Jackson agreed): worst shape, 754 min, and its neck
  is not vapour-fed.

---

## 2026-09-08 — Scored the four T = −20 °C arms; a 1.54x window bug

- Jackson ran the batch and noticed the neck fits and the shrinkage fits were
  not the same arms. They are not, and the reason is structural.
- **Best fit is D_v ×100**, on the neck: 2.24 µm RMS against their own ±1.7–2.4
  µm error bars (χ = 1.88), 1.86 µm short at 78 min. ×30 close behind (3.20 µm).
  Untuned is 18.7 µm under, M_0×5 is 10.7 µm over — same RMS, opposite signs.
- The ×30/×100 pair paid off exactly as intended: 3.3x more D_v bought +2.66 µm,
  so the attachment-limited ceiling is 63–65 µm, within ~1 µm of their 64.78. So
  at alpha_c = 0.1 the untuned shortfall is entirely a TRANSPORT shortfall.
- **No arm fits both observables.** Neck growth is driven by the internal
  curvature difference, recession by the external wall undersaturation, and both
  are fed by the same vapour — raising D_v strengthens the neck sink relative to
  the wall. 2a/2b recede 0.41 %/0.24 % against −2.93 %.
- **Found a real bug in run_batch_measure.sh.** It anchored the neck at t* but
  reported dR_large over the WHOLE run. R_large(t) is linear to R² = 1.0000 at
  fixed humidity, so that is a clean 120/78 = 1.54x overstatement, and every
  humidity Newton-stepped against it landed 1.54x too saturated. The untuned arm
  reads −2.92 % full-run (an apparent bullseye) and −1.90 % over the window the
  target actually refers to. Fixed: anchored window is now the reported one,
  full-run carried alongside so they cannot be conflated.
- Corrected humidities: 0.99715 (untuned), 0.99928 (×30), 0.99923 (×100). ×30
  and ×100 CONVERGING on nearly the same wall is the encouraging part — the
  effective-transport framing does not collapse into two independent fits.
- The derived series-resistance formula was off by 7–12x at high D_v (vs 10 % at
  nominal). It assumes the wall is the only sink; once D_v is large the neck
  competes for the same vapour. It is a starting point at high D_v, not a
  calibration.
- **Arm 3 should be dropped, not re-tuned.** Same nominal D_v as arm 1, 4x the
  wall undersaturation, 2.5x the recession — yet its neck reaches 75.5 µm vs
  46.1. Vapour-only physics says more wall loss means a slower neck (measured:
  45.71 undersaturated vs 56.26 saturated). Arm 3 inverts the ordering, which is
  what AC-fed neck filling looks like. Its shape is also wrong from their second
  data point on.
- New `postprocess/compare_arms_vs_molaro.py`: several arms on one pair of axes,
  scoring BOTH observables, because scoring only the neck hides half the result.
  Panel C is the trade-off — nothing sits at the origin.
- Recommended one more −20 °C round (×30 at 0.99928, ×100 at 0.99923) before
  −5 °C: the only open question is whether the neck survives a 7–12x stronger
  wall. Rough estimate says it costs ~5 µm, landing near 58 — but that is a
  two-point slope extrapolated across a factor 12, which is why it is worth a
  run rather than more arithmetic. Results in `studies/molaro_2019/three_options/`.

---

## 2026-09-03 — Molaro three-option comparison: solver knob, four arms, queued

- Jackson wants the −20 °C neck-growth shortfall presented as three explicit
  modelling choices instead of one result: untuned, tuned D_v, tuned kinetics.
  Built the whole set; nothing submitted (he runs the jobs).
- **Added `-mob_scale` / `-alph_scale`.** The obvious knobs could not do option
  3: `-mob_sub` / `-alph_sub` set absolute values on main()'s scalar path, and
  every Molaro run uses `-alpha_pointwise 1`, under which `SubKinetics()`
  rebuilds both per quadrature point and overwrites them — silently, the same
  footgun `-beta_sub0` already carries a warning for. The new options are
  multipliers applied on BOTH paths, defaulting to 1.0.
- Scaling is linear so every derivative carries its own factor and the analytic
  Jacobian stays exact. Missing one would have left the residual right and the
  Jacobian wrong — costing Newton iterations and dt, never correctness, so it
  would never have announced itself. New gate
  `studies/molaro_2019/verification/verify_kinetics_scaling.sh` checks all
  three things that matter: default is a no-op, the factors bite on the
  pointwise path, `-snes_test_jacobian` worst 5.54e-09 over 4 iterations.
- Because these break `alph_sub/mob_sub = 3*lambda_sub/eps` (the ratio K&P's
  matched asymptotics calibrated) by 500x, any run setting them now prints a
  yellow banner saying it is a fit, not a parameter choice.
- Two test-side bugs the gate found in itself, worth remembering: the 5x ratio
  came out 4.999822 because the banner prints %.4e (print precision, not
  error), and PETSc writes `||J - Jfd||_F/||J||_F = <x>`, not the word "ratio"
  — the first grep matched nothing and reported a false failure.
- **Four arms, not three.** D_v ×30 is where the measured ~D^0.3 rate puts a
  match (the 2026-08-19 ×10 arm reached 56.26 µm vs their 64.78), but
  L* = D_v·beta_HK is 41.8 µm at ×30 and 139 µm at ×100 — past the domain's
  transport lengths the model is attachment-limited and more D_v buys nothing.
  ×30 alone cannot separate a successful extrapolation from a saturating one.
  The banners already show it setting in: alph_sub 4.5e5 → 6.13e5 from ×1 to
  ×30, then only 6.18e5 at ×100.
- Every arm carries alpha_c = 0.1 and a wall calibrated to the −2.93 % grain
  recession. The wall value differs per arm only because the series resistance
  differs (1−h = 2.05e-3 nominal, 1.16e-4 at ×30, 7.0e-5 at ×100, 8.10e-3 for
  the kinetics arm, each ×0.911 for the Newton factor measured on the nominal
  arm). The ×30/×100 values are delicate — at high D_v almost no
  undersaturation drives the same recession — so each header says to measure
  dR_large and Newton-correct rather than trust h.
- **The caveat that has to travel with arm 3:** AC curvature motion is
  deliberately not coupled to vapour, so M×5 with the source ÷100 makes most of
  its neck growth non-mass-conserving AC relaxation. `tot_ice` drift must be
  reported beside its neck curve. Its provenance is weaker than it looks too —
  `BestParams/Group1/params.dat` records those factors in NASAv2.c's
  `flag_Tdep == 0` branch while both archived runs set `flag_Tdep = 1`, so the
  record may describe the intent rather than the run.
- Minute cadence went into each `.opts` rather than `--extra-opts`, so every arm
  is reproducible standalone: `-t_out_log 0 -outp 0 -n_out 121` and `-dtmax`
  2.0e2 → 3.0e1. `-t_out_log` is a COUNT of log-spaced snapshots, not an
  interval, and an explicit `-t_interv` is silently overwritten from `-n_out`
  after options parsing — hence that exact combination.
- Fixed a silent failure in `batches/curvbc_Dv10_dom23.txt`: it named the
  deleted `h0.99797` file, and `submit_batch.sh` skips a missing arm and still
  exits 0, so it would have run 2 jobs of 3 and reported success.

---

## 2026-09-02 (final, 10) — Restarted the alpha_c study as a sweep

- Jackson: the three-constants framing was the wrong one, and the panels with
  alpha_c on the x-axis were what he was after. Replaced
  plot_alpha_constant_constraints.py with plot_alpha_c_sweep.py: alpha_c swept
  over [1e-4, 1] on every panel, literature band shaded on every panel, and
  beta_sub / eps / Nx plotted against it as asked.
- Six panels: beta_sub(alpha_c) with beta_HK drawn underneath it; the four K&P
  bounds (the mechanism); eps; Nx; f_kin (validity); L* (regime).
- ANSWERED his question about beta_sub's T-dependence, in the figure and not
  just in prose. beta_HK moves 8% over -40..-1 C (just the sqrt(T) in the mean
  thermal speed); rho_vs falls 44x. So the entire spread in beta_sub is the
  rho_vs(T)/rho_i factor converting scaled to unscaled -- one kinetics seen
  through a collapsing vapour density, not three kinetics. Panel 1 now draws
  beta_HK as a single line below the beta_sub family so the ~1e6 gap between
  them IS rho_vs/rho_i, visibly.
- Numbers: cheapest alpha_c = 0.112 at -40 C, 0.039 at -20, 0.020 at -5. The
  Nx <= 1e4 window narrows as it gets colder -- 0.0009-0.45 at -5 C but only
  0.026-0.48 at -40 C. f_kin falls to 0.64 above alpha_c = 1e-1. L* drops below
  the grain radius at alpha_c = 1.6e-3 and the neck radius at 1.0e-2, which is
  why raising alpha_c past ~0.01 buys progressively less.
- Layout fix the sweep forced: on an alpha_c axis the literature band is
  already a translucent fill, so the binding-bound span became a second fill on
  top of it and the two mixed to grey. Replaced with a dashed rule at the
  switch plus the two names (_mark_binding), leaving the band as the only fill.

---

## 2026-09-02 (final, 9) — figstyle.py, and the constant-alpha_c study

- Extracted `preprocess/figstyle.py`: the type scale, the width ceiling and its
  assertion, compact mode, the grouped-legend layout, off-scale marking,
  binding-region shading, and the emit() driver that writes panels, per-panel
  legends, the master grid and the legend strip. plot_libbrecht_constraints.py
  now imports it and its 14 outputs are BYTE-IDENTICAL to before the refactor
  (checked with cmp), so this is a pure move.
- New `preprocess/plot_alpha_constant_constraints.py` ->
  `studies/alpha_c_sizing/`. Jackson asked for the same chain without the
  Libbrecht data: assume a constant alpha_c at 1e-1, 1e-2, 1e-3 and see what
  each costs. Six panels: beta_sub(T), eps(T), Nx(T), then three with alpha_c
  on the x-axis -- the four bounds, Nx, and f_kin.
- The result is more interesting than expected. B-HEAT/B-VAPOR scale as
  1/alpha_c and B-KINETIC as alpha_c, so Nx(alpha_c) is V-SHAPED with a genuine
  optimum: alpha_c = 0.11 at -40 C, 0.039 at -20, 0.020 at -5. Both ends are
  expensive (2.6e6 nodes at alpha_c=1e-4 and -40 C; 2.1e4 at alpha_c=1), and
  both exceed the 1e4 practical ceiling. The optimum sits at the TOP of the
  literature band, not the bottom.
- alpha_c = 1e-3 is the costly choice of the three: 3.4e4 across x at -20 C and
  2.6e5 at -40 C. 1e-1 and 1e-2 are both under the ceiling everywhere.
- The catch at the top: f_kin (kinetic share of the tau_sub bracket) falls from
  1.00 at alpha_c <= 1e-2 to 0.64 at 1e-1. comp_eps flags below 0.5, so that is
  acceptable but no longer generous -- the mesh wants alpha_c high and the
  asymptotics want it low, and 1e-2 is comfortable on both counts.
- Temperature gets a sequential ramp (magma) rather than three more categorical
  hues: it is an ordered variable, and the master legend carries the bound
  colours alongside it, where a repeat would have been ambiguous.

---

## 2026-09-02 (final, 8) — Added sigma = 1e-3

- Jackson asked for a third curve at sigma = 1e-3, one plain decade below
  Libbrecht's chamber range. Added with its own colour (C[3] pink) and its own
  linestyle (dash-dot), and -- importantly -- its own legend group,
  "Extrapolated", so it is never read as something Libbrecht measured. The
  4th field of SIGMA_CASES is now a group key that also selects the linestyle,
  which kept every existing 4-tuple unpack site working.
- What it shows: alpha_c sits inside the literature band only over -10.6..-1 C,
  and is on the 1e-30 floor by about -19. Nx = 4.5e16 at -20 C and 2.6e32 at
  -40 C, with eps 26 orders of magnitude below a water molecule. Nx grows as
  exp(+sigma0/sigma), and that is the whole mechanism.
- VIEW_NX bottom 4e2 -> 3e2: the new curve's minimum is 388, and at 4e2 it was
  producing a spurious off-scale marker at the warm end.
- Documented Lx: it is 4.50e-4 m, the x-extent of the Molaro dom2 production
  domain (inputs/geometry/molaro/..._L450x225um_..._dom2.opts). It enters only
  as Nx = ceil(sqrt(2)*Lx/eps), i.e. linearly, so it fixes where panel 6's
  axis sits and not the shape of anything on it. Said so in the CLI help and
  the README.
- Dropped a pronoun for Libbrecht from the docstring and README: their
  pronouns are not stated in anything I have, and "his" was a guess.

---

## 2026-09-02 (final, 7) — Per-panel legends

- Jackson: each individual plot needs a legend, inline or separate. Added
  `--panel_legend {separate,inline,none}`, default separate:
    * separate -> `<panel>_legend.png`, 3 in wide, 0.78-1.99 in tall, listing
      exactly that panel's entries;
    * inline -> one self-contained image per panel, 3 x 3.18-4.39 in, legend in
      a dedicated gridspec row under the axes (sized from the row count so the
      legend does not steal height from the plot);
    * none -> panels only, fig7_legend.png covers the set.
- `_legend()` now RECORDS its groups on the axes even when compact suppresses
  drawing, and both modes read that back -- so a legend cannot list something
  the panel did not draw. `_grouped()` gained a stacked single-column mode
  (ncol=1, no padding, longer handles so a dash pattern is visible at 10 pt).
- Two bugs the per-panel legends exposed and fixed:
    * the reference labels were written twice, once on the axhline and once in
      the legend group, and `_lbl()` made the two drift -- panel 6's production
      mesh entry silently vanished. Each is now bound to a local and reused.
    * the label collapse to "what we run" was keyed on _compact, so a per-panel
      legend lost the value it had room for. Split into `_SHARED`, set only
      while the master draws: shared legends collapse, per-panel ones keep
      "production mesh, Nx = 5394".

---

## 2026-09-02 (final, 6) — Dropped the experiment-specific sigma curves

- Jackson: remove the wall-BC and neck-fillet curves. They imply a beta_sub
  from an alpha_c far outside the literature band (i.e. one we would never
  run), and they are specific to one digital experiment when the case should
  be general. Both gone; SIGMA_CASES now holds only Libbrecht's own chamber
  conditions, sigma = 1e-1 and 1e-2.
- The argument is STRONGER for it, and now sits entirely inside Libbrecht's own
  calibration range:
    * at his upper condition sigma = 1e-1 the law returns alpha_c = 0.33..0.96,
      3-10x ABOVE the literature band's ceiling, everywhere;
    * at his lower one sigma = 1e-2 it falls BELOW the band's floor colder than
      -29.7 C; by -40 C alpha_c = 1.7e-5, beta_sub = 4.0e9 s/m, eps = 0.40 A
      (an eighth of a water molecule) and Nx = 1.6e7 -- eleven times more nodes
      than the domain has molecules across it. Nx passes 1e4 by -25 C.
  So there is no single sigma at which the law sits inside the band across the
  range. That is the structural point, and it needs none of our conditions.
- primary_sigma default 2.7e-3 -> 1e-2 (it must be a plotted case); panel 5's
  title now formats whichever sigma is primary instead of hardcoding one.
  Linestyle key is now "solid"/"dashed" rather than "ours"/"lab".
- Default --label is now "reference case: 450 x 225 um grain pair": the
  geometry and v_n are unavoidable (Eq. 45 needs a velocity, Nx needs a domain)
  but they set the axis scale, not the conclusion. Docstring and README say so.
- README rewritten around the general case, with a "What is deliberately not
  plotted" section recording why the two curves were removed.

---

## 2026-09-02 (final, 5) — Individual panels down to 3 in

- Jackson asked for the individual plots at ~3 in wide. `--panel_width`
  (default 3.0) now sizes them, 3.00 x 2.40 in at 200 dpi; `--width` keeps its
  old job of sizing the master and the legend strip and capping everything.
- Below COMPACT_BELOW_IN = 6 the panels are drawn in the compact mode built for
  the master, so a 3 in panel gets a short title, short y-label, no prose and
  no legend. `--panel_width 10` restores the fully annotated version -- one
  flag, one set of panel functions, no divergent code.
- Added `fig7_legend.png` (10 x 1.15 in): the shared legend on its own, since
  the small panels no longer carry one. Built from the master's own handle
  dict via master_groups(), so the three can never disagree.
- Two fixes the 3 in size forced: the binding-region names moved to whichever
  edge the off-scale markers are NOT on (top in panel 5, bottom in panel 6 --
  there is no room to share an edge), and both they and the markers gained a
  white backing. Off-scale markers now clip to the frame in compact mode; sat
  proud of it they landed in the title.

---

## 2026-09-02 (final, 4) — Master figure, 10 x 6.6 in

- Jackson asked for a master plot: all six panels, 10 in wide, 10 pt floor.
  Built `fig0_master.png` (10.00 x 6.60 in @ 200 dpi), 3 x 2.
- Getting six panels into a third of the width each needed a COMPACT mode
  rather than a smaller font: `_COMPACT` toggles short titles, short y-labels
  on panels 1 and 6, no prose annotations (the sigma0 kink callout, the
  factor-27 block, the literature-band labels, panel 4's equation, panel 2's
  T marks), and no per-panel legend. It is a flag inside the same panel
  functions, so the master and the standalone panels cannot drift.
- One shared legend at the foot instead of six. Panels 3-6 each draw a dotted
  black "what we run" line with a different label; in compact mode they share
  the label "what we run", which collapses four legend entries into one.
  `_legend` split into `_entries` (label -> handle, unioned across axes) and
  `_grouped` (the titled-column layout), so a figure-level legend reuses the
  same code as the per-panel one.
- Off-scale markers drop a row in compact mode: the binding-region names sit on
  the same edge and there is a third of the width to keep them apart in.
- Compact type: title 12, labels 10.5, ticks/legend/notes 10. Floor still 10.

---

## 2026-09-02 (final, 3) — Dropped the contact sheet

- Jackson, on the restacked overview: "This is 10 inches tall, I want 10 inches
  wide." Correct. The six slide panels were and are 10.00 wide x 5.80 tall
  (verified from the PNG IHDR + pHYs chunks, not the figsize); fig0_overview
  was the only portrait thing in the directory, at 10 x 34.8.
- Deleted it and the code that built it. Six panels cannot be laid out inside a
  10 in width and stay legible, so there is no arrangement worth keeping -- the
  contact sheet was my idea, not a deliverable, and it broke the width rule
  twice. The docstring and README now say outright that no combined figure
  exists and why.

---

## 2026-09-02 (final, 2) — 10 in width is now a hard ceiling

- Jackson: nothing may be wider than 10 in, these go on PowerPoint slides.
- The six panels were already exactly 10.00 x 5.80 in with correct pHYs DPI
  metadata (checked the chunk directly, not the figsize). The violator was
  fig0_overview.png at 30 x 11.6 in -- my contact sheet, three panel-widths
  across.
- Overview restacked into ONE column, 10 x 34.8 in at 110 dpi. Two columns
  would give 5 in per panel, which the four-group legend cannot fit. It is a
  review sheet, not a slide asset, and the README now says so.
- Added `--width` (default 10.0) and `--dpi` (default 200), and a `_save()`
  helper that ASSERTS the width ceiling on every figure and prints the physical
  size. A figsize edit can no longer silently produce something unusable.
- Noted in the README: PowerPoint that ignores the PNG DPI tag inserts these at
  width*dpi/96 = 20.8 in. Setting the width box back to 10 in loses nothing
  (the image is then 200 dpi at 10 in); `--dpi 96` gives drop-in sizing if
  preferred.
- Overview suptitle split across two lines -- as one line it was wider than
  10 in and overflowed both ends.

---

## 2026-09-02 (final) — Grouped legends, 10 pt floor, 10 x 5.8 panels

- Panels regenerated at 10 x 5.8 in / 200 dpi (10 x 5 of plot plus a legend
  strip), with no type below 10 pt: FS_TITLE 15, FS_LABEL 13, FS_TICK 11.5,
  FS_LEG 10, FS_NOTE 10. Verified by resolving every fontsize expression in
  the source -- min is exactly 10.
- The flat 8-entry legend strip was a lookup problem. `_legend()` now takes
  [(heading, [labels])] and exploits matplotlib's COLUMN-MAJOR fill: pad each
  group to equal length and every group lands in its own column under its own
  bold heading. Groups are consistent across panels -- "Which bound binds",
  "Libbrecht's chamber", "Our conditions", "Reference".
- Because the heading now carries the provenance, the entries shrank to the
  number alone: "sigma = 1e-1" instead of "Libbrecht chamber, sigma = 1e-1",
  and "sigma = 2.7e-3  wall BC" instead of "Molaro wall BC, sigma = 2.7e-3".
- Panel 5's "<- shaded" suffix moved into the title, which now says outright
  that the shading follows sigma = 2.7e-3.
- Trimmed dead space: VIEW_BETA bottom 2e2 -> 1e3 (nothing runs below 1.5e3),
  VIEW_NX bottom 3e2 -> 4e2 (lowest curve 6e2).

---

## 2026-09-02 (end of day) — Legends outside; IguanaTeX snippets actually work

- **The IguanaTeX snippets did not generate.** I had validated every block
  wrapped in \[ ... \], assuming that is what IguanaTeX does. It is not:
  IguanaTeX supplies \documentclass ... \begin{document} and drops the paste
  into the body in TEXT mode. `aligned` needs an enclosing math mode, so every
  block failed. Fixed: `aligned` -> `align*`, and every bare-math block now
  carries its own \[ ... \]. Also dropped \gtrsim (block 13) -- it is amssymb
  and IguanaTeX's preamble carries only amsmath. All 13 blocks now compile
  against the EXACT wrapper Jackson pasted, and the test in docs/tex/README.md
  uses that wrapper rather than my earlier assumption.
- Legends moved OUT from under the curves to beneath the axes, 2-3 columns,
  every panel. The reserved-band trick from this morning was worse than the
  problem: it cost 1.5-2 decades of axis on panels 2/3/5/6 and still crowded
  the region labels. Windows reverted to the tight zoom (alpha_c to 2.5,
  Nx to [3e2, 1e6]).
- Legend labels shortened: "Libbrecht chamber, sigma = 1e-1" -> "sigma = 1e-1
  (Libbrecht)", the bound formulas dropped to "B-KINETIC binds (K&P 45)" (the
  formulas live in docs/tex now), and the reference lines to "production run",
  "Nx = 1e4 practical ceiling" and so on.
- Layout switched to constrained_layout, which accounts for legends outside the
  axes; tight_layout does not. The overview is now 3 x FIGSIZE wide (30 x 15)
  so each panel gets the standalone's area -- at 24 in the outside legends
  overflowed into the neighbouring column.

---

## 2026-09-02 (later still) — Slide-scale type; legends off the curves

- Jackson: legends in panels 5 and 6 were covering curves, panel 4's equation
  needed more air, and the whole thing has to read from the back of a room.
- Type scale is now one scheme for both the standalone panels and the
  overview: title 15, labels 13, ticks 11.5, legend 10.5, notes 10. Standalone
  figures went 8.2x5.8 -> 10x7 in, the overview 20x11.4 -> 24x13.6, so the
  per-panel area stays comparable and one font scheme serves both.
- Every crowded panel now reserves a band that NO DATA CAN REACH and parks its
  legend there, instead of floating it over the curves:
    * panels 2, 3: above alpha_c = 1 (physical ceiling, drawn and labelled)
    * panel 5: above the largest resolvable eps
    * panel 6: below the smallest Nx
  Panels 5 and 6 stay exact reciprocals because Nx's reserved band is at the
  bottom and eps's is at the top -- same band, seen from the two ends.
- Panel 4's equation gets a blank line between it and the heading, and sits in
  the title at 13 pt.
- Panel 1: moved the factor-27 note to the upper left (the only corner with no
  curve, legend or arrow) -- it was colliding with the kink callout in the
  overview -- and trimmed the dead headroom to ylim 0.45.

---

## 2026-09-02 (later) — Zoomed the Libbrecht panels to the usable window

- Jackson: the beta_sub equation box was sitting on panel 4's legend, and the
  full-range axes wasted the detail on values we could never run. Fixed both.
- Panel 4's defining equation moved into the axis title, out of the data area
  entirely -- it cannot collide with a legend or a curve there.
- Every axis now clipped to the LITERATURE band opened up two decades each
  side: alpha_c [1e-5, 1], beta_sub [2e2, 2e8] around M&F's [2e4, 2e6], Nx
  [3e2, 1e6] around the Nx = 1e4 practical ceiling. The eps window is the
  exact reciprocal of the Nx window so panels 5 and 6 read against each other.
  The usable structure is now legible: at sigma = 1e-1 Libbrecht's own alpha_c
  sits right on the 1e4 ceiling, and the crossovers are visible instead of
  being compressed into a hairline.
- `_mark_offscale()` puts a triangle on the frame where a curve exits and
  states the extreme it reaches (3e+32, 1e-30, ...), so clipping never reads
  as missing data. Markers stagger by curve index and carry a white backing.
- Dropped the molecular-limit line (a = 3.19 A, Lx/a = 1.4e6) from panels 5-6:
  it belongs to the regime we just zoomed out of. It stays in the README, the
  .tex and the console summary.
- Added `docs/tex/constraints_iguanatex.txt` -- Jackson wants to paste single
  equations into PowerPoint via IguanaTeX, not \input fragments. 13 numbered
  snippets, amsmath/amssymb only, each regression-tested to compile inside
  \[ ... \] (which is what IguanaTeX wraps them in). Header lines are
  %-commented so a sloppy copy is harmless. The recheck script is in
  docs/tex/README.md.

---

## 2026-09-02 — Regenerated the Libbrecht intractability case; constraints in LaTeX

- Added `preprocess/plot_libbrecht_constraints.py`: six slide-sized panels plus
  a combined overview, tracing Libbrecht (2017) sigma0(T) -> alpha_c -> beta_sub
  -> eps -> Nx. Every eps and mesh number goes through `comp_eps.compute_eps()`
  itself, so the figures cannot drift from the sizer. Output in
  `studies/libbrecht_kinetics/` with a README stating the argument.
- The load-bearing input is v_n. Eq. (45) only bites if the front moves, so the
  default is Molaro's own MEASURED integrated neck rate 3.416e-9 m/s from
  `studies/molaro_2019/alpha_c_estimate.csv`, not comp_eps's generic 1e-9. The
  README says explicitly that `--vn_feature` makes Eq. (45) collapse to
  eps <= R_feat and is therefore circular, not a rebuttal.
- Four sigmas plotted: Libbrecht's own chamber conditions (1e-1, 1e-2) against
  ours (2.7e-3 = the Molaro wall undersaturation; 4.5e-4 = d0/rho_fillet). At
  -20 C the wall-BC value already demands Nx = 1.4e7 (9.2e13 nodes, eps = 0.47
  angstrom) and the fillet value 3.4e31 (5.7e62 nodes, eps 25 orders below a
  water molecule). Production is Nx = 5394 / 14.5 M nodes at eps = 0.118 um.
- B-VAPOR and B-CURV never bind for this geometry: D*_ia < D_v makes B-HEAT the
  tighter of the two K&P Eq. 43 channels, and 0.05*R_ave = 4.3 um is a decade
  loose. Only B-HEAT and B-KINETIC appear in the shading.
- Added `docs/tex/`: `constraints_kinetics.tex`, `constraints_eps.tex`,
  `constraints_derived.tex`, `constraints_libbrecht.tex` (beamer-ready
  fragments, no preamble) and a compilable `constraints_standalone.tex`.
  Transcribed from comp_eps.py, including the scaled/unscaled beta trap, the
  D_heat channel choice, and the alpha_sub/M_sub identity.
- .gitignore: narrow exception so `studies/libbrecht_kinetics/*.png` is tracked,
  matching the existing carve-outs for verification and docs figures.

---

## 2026-08-26 — Vector contour export for Figure 1

- Added `postprocess/contour_svg.py`: extracts a level set from a `solV_*.vts`
  snapshot and writes it as a clean, editable SVG (one `<path>` per loop, um
  coordinates, mm page size, pt stroke weight, named groups for Inkscape).
  Motivation: ParaView/matplotlib SVG exports are clip-path soup and cannot be
  edited by hand.
- `--mirror` reflects about r = 0 and rejoins the open axisymmetric contour into
  a single closed outline; the half-plane form closes along the axis instead.
- Exported the phi_i = 0.5 outline at the final step (288, t = 7210.28 s) of the
  Dv10 curvature-BC Molaro T = -20 C r = 14 um run, mirrored and half-plane, to
  the manuscript Figure1__SinteringMechanisms folder in iCloud, each with a PNG
  preview. Final neck half-width ~30.5 um (from 14 um).

---

# Activity log — enceladus_DSM

Newest entries first.

## 2026-08-18 (later) — Rung 0 reviewed; four output/consistency bugs fixed

Rung 0 (10-step IC check, job1059799) ran clean. The IC is confirmed
quantitatively, not just visually: ice volume +0.0073 % vs analytic (matching
the diffuse-tail correction (4pi^3/3)R eps^2/V exactly, and the same figure
verify_grain_shrinkage.py predicts), interface area +2.40 %, 5-95 % band 5.95
eps / 8.42 elements vs 5.889 / 8.33, 1-99 % band 9.31 eps / 13.17 vs 9.190 /
13.00, and phi on the axis at the contact = 0.5748 -- a pure cusp sampled
7.8e-8 m off the exact point, under half a grid spacing. No SNES/KSP failures.

Scope caveat: the run covered 5.03 ms of 7200 s (7e-5 %), so tot_ice is
unchanged to 7 s.f. and the CFL limiter was never exercised (0 caps, 0
rollbacks, dt reached only 1.8e-3 s). That check moves to rung 1.

Not problems, explained and left alone:
- "OUTPUT DATA ERROR" is a bare PetscPrintf, gated on n_out_log <= 0, and only
  fired because rung 0 passed -t_out_log 0. Production sets -t_out_log 80.
- Temperature outrunning vapour is xi_v = 1e-3: over 5.03 ms heat penetrates
  268 um and vapour 10.5 um. Expected.
- 3 unused PETSc options (-ksp_gmres_restart under bcgs, -Lz/-Nz in 2D).

Fixed:
- **The banner printed kinetics the solver does not use.** Under
  -alpha_pointwise 1 it showed tau_sub = 6.8e1 s from the IGNORED -beta_sub0
  (alpha_c = 8.0e-3) against a true 7.8e0 s -- an 8.7x error I read when sizing
  -dtmax. Now evaluates AlphaCondensation + SubKinetics at the IC state and
  prints those, flagging when alpha_c sits ON the -alpha_hi clamp (which
  -alpha_c0 1.0e-1 against -alpha_hi 1.0e-1 does exactly).
- D_v banner line printed the raw STP constant, 13 % above what VaporDiffus
  evaluates at -20 C. Now prints D_v(T0) with D_v0 in parentheses.
- enceladus_main.c built the startup tau_sub from the same uncorrected
  dif_vap while SubKinetics uses VaporDiffus -- a 13 % disagreement between
  two paths that should match. Both now use D_v(T0).
- **comp_eps.py's xi_v check had the inequality backwards**, warning when xi_v
  EXCEEDED rho_vs/rho_i. xi_v scales diffusion and the source but not storage,
  so the storage error is rho_vs/(xi_v rho_i) and larger xi_v is MORE
  quasi-steady. Now warns below 10*rho_vs/rho_i and reports the storage error
  (0.092 % at the default) and tau_vap instead of a pass/fail.
- estimate_vapor_bc_molaro.py printed the vapour transient as L^2/D_v, omitting
  xi_v and understating tau_vap by 1000x. Now prints tau_vap with the scaling
  and its margin against eps/v_n, which scales as L^2 (dom2 37x, dom3 17x,
  dom4 9.3x -- all fine, dom4 worth watching).
- Deleted a material_properties.c comment referencing a mob_scale field that
  does not exist.

Domain size: Jackson raised it as unsettled. Rung 1 now runs dom2 AND dom3 at
h = 1.0000 to measure the effect rather than rely on the (a/L)^3 estimate.
Nothing submitted yet.

---

## 2026-08-18 — Interface-width conventions, then the Molaro 2019 campaign setup

**Part 1: eps is Moure & Fu's, not Kaempfer & Plapp's W.**

- Re-derived the K&P (2009) Eqs. 43/45 bounds against this solver's own
  Allen-Cahn equation, from the paper text rather than from the existing
  docstrings. The solver's well is (1/2)phi^2(1-phi)^2 with an eps^2 gradient
  term -- M&F's -- so the equilibrium profile is logistic and `eps` IS M&F's
  eps. K&P's Eq.(33) uses a +-1 well with profile tanh(x/(sqrt(2) W)), so their
  W = sqrt(2)*eps. Confirmed structurally against the M&F PDF (their Eq. 5
  triple well is the same 1/2-normalised form, and they write the constraint in
  eps, not W).
- Nothing numerical was wrong: a1 = 5 and a2 = 0.1581 are the constants for
  M&F's well and already absorb the sqrt(2). Verified exactly --
  5 == (5 sqrt(2)/8)*4, and a1*a2 = 0.79 in eps-units vs 0.78 in W-units.
  Every committed opts case reproduces its eps and mesh unchanged.
- Renamed the mislabelled "beta_eff/beta_target > 0.9" diagnostic to the
  thin-interface expansion parameter delta = a1 a2 eps/(D beta_HK). K&P Eq.(40)
  quantifies the error you make when you DON'T compensate, but tau_sub carries
  the a2 terms and does compensate, so the residual is O(delta^2). Now also
  reports delta_ice - delta(D*_ia), the honest uncertainty on beta from
  compensating at the mean while violating the ice channel.
- B-CURV was R_ave with the safety factor on top; now eps <= eps_over_R * R_ave
  (--eps_over_R, default 0.05) with no safety factor. chi means curvature only.
  Fixed the "~7.5 elements" claim (it is 8.33) and the "2 sqrt(2) eps Karma
  width" (the asymptotic W is sqrt(2) eps, so h = eps/sqrt(2) is W/2, i.e. 2
  elements per width -- mid-range for Karma-Rappel practice, not 4 per a width
  that does not exist). Docs and comments cut ~40 %.

**Part 2: Molaro et al. (2019) -20 C campaign setup, all parameters derived.**

- `preprocess/estimate_alpha_c_molaro.py` inverts Gibbs-Thomson + series
  resistance at the neck against their measured dr/dt. The attachment-only
  limit needs no geometric assumption and gives alpha_c >= 0.139; the alpha_c=1
  transport ceiling shows the observed rate exceeds what vapour alone delivers.
  The saturation sweep shows only 1.25x headroom above alpha_c = 0.1, because
  Lambda = beta_HK D_v/rho is already 0.29 there. **alpha_c cannot be tuned to
  close the gap** -- it tops out near 50 % of their rate at any value, which is
  the surface-diffusion share docs/molaro_validation_synthesis.md sec. 4 finds
  independently. Raising alpha_c also tightens the K&P bound (L* ~ 1/alpha_c).
- `preprocess/estimate_vapor_bc_molaro.py` does the same for the Dirichlet
  humidity: h = 0.99728 at L/a_eff = 3, nearly alpha_c-independent but strongly
  L-dependent, so the previously fitted h = 0.998 does not transfer from the
  old 121 um domain.
- Two findings about their data. (1) Fit the LARGE grain: its 78-min trend is
  4.4 sigma and its least-squares slope (-2.93 %) reproduces the -3 % their
  caption quotes; the caption's -4 % for the small grain is not in the same
  table (endpoint -0.69 %, min -2.40 %, fit -0.89 %, all inside its own +-2 %).
  (2) The differential is NOT a ripening signal -- the imposed wall
  undersaturation outweighs d0*(2/R_sm - 2/R_lg) by 343x.
- eps = 2.5852e-07 set by the NECK FILLET (rho >= 6 eps at their FIRST data
  point), which resolves their entire r/R = 0.19-0.37 range. Every K&P ceiling
  is looser at alpha_c = 0.1, so safety never binds (0.999).
- Three domain arms at L/a_eff = 2.01/3.03/4.01 (the old geometry was 1.08, with
  the wall 20 um from the ice and a predicted ~58 % neck error), five humidity
  arms, and the batch files for both.
- `postprocess/grain_shrinkage.py` + an analytic tangent-pair gate under
  `studies/molaro_2019/verification/`. The gate caught two real defects: the
  default split plane was the midpoint between grain CENTRES, 14 um from the
  contact for unequal radii, moving +1.3 % onto the small grain (half the
  signal being fitted) -- now the radical plane; and splitting the trapezoid
  rule at an array index dropped the segment straddling the split.
- `postprocess/run_batch_measure.sh` measures on the cluster and emits one
  summary.csv, since a dom3 arm's snapshots cannot be moved.
- Nothing has been submitted. Next step is the 10-step IC check on HPC.

---

## 2026-08-14 — plot_growth_rate.py: interface velocity v_n as a ParaView field

- New macro `scripts/paraview_macros/plot_growth_rate.py` renders the interface
  normal velocity derived in docs/curvature_driven_growth.md:
      v_n = -3*M*eps*kappa + (eps*alph_sub/(5*rho_ice))*(rho_v - rho_vs)
  v_n > 0 = ice growing. Adds V_normal, V_curvature, V_phasechange and
  V_normal_um_per_day, masked to the diffuse band.
- **Chains onto plot_rhovsI rather than recomputing kappa.** It consumes that
  macro's Curvature / Supersaturation / RhoVS_I arrays, so the curvature
  implementation (which took three rounds to get right) exists once.
- Emits the decomposition, not just the total, because on the wedge run the two
  terms are ~1e-11 each and **cancel by a median of 88.5%**, leaving v_n ~5e-13.
  Plotting v_n alone would hide that the net is a small residual of two large
  opposing rates.
- mob_sub / alph_sub / rho_ice / eps are read from the run's own outp.txt
  banner (they are DERIVED at startup from d0_sub0/beta_sub0 and appear in no
  .opts), with PV_* env and constant overrides; provenance is printed per value
  and the macro refuses to guess if it cannot find them.
- Cross-checked against postprocess/gt_balance.py, which reaches the same
  quantity by the independent route (sigma - d0*kappa)/beta. On the phi=0.5
  contour: concave +5.264e-13 vs +5.20e-13, convex -4.955e-13 vs -4.97e-13.
- Band medians differ from contour values (+6.28e-13 vs +5.26e-13) because
  kappa varies across the band; the docstring says to read the contour, and
  prints the instruction after running.
- Hit the ParaView builtins-shadowing trap a third time, and here it is a real
  user-path bug rather than a test artifact: clicking plot_rhovsI first runs a
  Programmable Filter that star-imports over max/min/sum in __main__, which
  macros share. Guarded with builtins bindings.

---

## 2026-08-13 — Where curvature actually drives growth: docs/curvature_driven_growth.md

Jackson asked why a growing interface reads UNDERSATURATED when the only
explicit phase-change term is proportional to (rhov - rhoIvs), and where
curvature enters at all given d0_GT was deleted. Written up in full.

- **Answer.** Capillarity is carried by the Allen-Cahn term, not by rho_vs.
  Substituting the equilibrium profile kills the AC bracket and leaves
  -3*M*eps*|grad phi|*kappa: motion by mean curvature. Projecting the residual
  onto the translation zero mode f' (Fredholm solvability, since L f' = 0 by
  translation invariance) gives
      v_n = -3 M eps kappa + (eps*alph/(5 rho_ice))(rhov - rhovs)
  i.e. the Gibbs-Thomson condition  s = d0*kappa + beta*v_n  with
      d0   = 15 M rho_ice/(alph_sub rho_vs)
      beta = 5 rho_ice/(eps alph_sub rho_vs)
- **d0 checks out to five decimals**: 1.0166e-9 m from the run's own M and
  alph_sub, vs d0_sub0 = 1.0166e-9 printed by the run, vs the physical
  gamma*Vm/(R*T) = 1.0168e-9. The hard-coded a1 = 5.0 IS the
  int f'^2 / int loc*f' ratio, (1/6eps)/(1/30).
- **beta is 22% high at leading order**, and the gap is fully accounted for:
  it equals 5*a2*eps*(1/diff_sub + 1/dif_vap)*rho_ice/rho_vs, the thin-interface
  correction the code subtracts when building tau. Implied diff_sub = 7.7785e-6
  matches enceladus_main.c:717's 0.5*(k_a/rho_a cp_a + k_i/rho_i cp_i) to four
  digits. a2 enters beta only, never d0.
- **The paradox resolves**: at the concave surface d0*kappa = -5.05e-6 and the
  measured s = -4.71e-6, so relative to its own (depressed) equilibrium the
  interface is SUPERsaturated by +3.4e-7 and grows. It is undersaturated only
  against a flat surface.
- **New `postprocess/gt_balance.py`** tests s = d0*kappa + beta*v_n on any run:
  reads M/alph_sub/rho_ice/eps from the run's outp.txt, samples the phi=0.5
  contour, reuses plot_rhovsI.py's own filter for kappa. On the wedge run,
  5702 points over 8 timesteps: median |s - d0*kappa|/|d0*kappa| falls from
  1.000 at t=0 (vapour initialized uniform, far off equilibrium) to 0.103 at
  90 d. It RELAXES onto the GT line, which is the evidence the condition is
  emergent rather than imposed. Concave grows (+5.2e-13 m/s), convex
  sublimates (-5.0e-13 m/s). Figure + CSV in docs/figures/.
- **Practical consequence recorded**: do NOT add an explicit d0_GT*kappa term
  to RhoVS_I — it would double-count capillarity the AC term already supplies.
  The lever is -d0_sub0. Also noted that Supersaturation_GT ~ beta*v_n, i.e.
  it is an interface-velocity field (positive = growing).

---

## 2026-08-12 (later still) — "Bunny ears": a cancellation, not a denominator

Jackson reported a symmetric cusp in the curvature profile across the band.
Real, and a third distinct defect after the eps_reg residue.

- **Not the denominator.** Measured the equipartition ratio binned by phi on
  the wedge: 1.073 at the band edges, 0.990 mid-band — an 8% swing, against a
  36% peak-to-trough in kappa. The denominator could not explain it.
- **Cancellation in the numerator.** `-(L - n.H.n)/G` forms a difference whose
  operands are `|1 - 2 phi|/(eps*kappa)` times larger than the result: 238x at
  phi = 0.03 for the wedge, exactly 0x at phi = 0.5. Discretization error in
  the second derivatives is amplified by exactly that profile — none mid-band,
  most at both edges. That IS the bunny-ear shape.
- **Fix: normalize first, differentiate second.** kappa = -div(n) with n built
  pointwise and handed back to VTK's gradient as a point array
  (`dsa.VTKArray` + DataSet/Association). The large f'' terms then cancel
  exactly at the divide instead of approximately inside a difference of
  discretized derivatives, and what gets differenced is an order-1 unit vector.
  No denominator at all.
- **Resolution sweep added to the gate**, which is what makes the case:
  MAX band error on an analytic disc, divergence vs bracket —
  dx/eps 0.33: 0.87% vs 4.53%; 0.70: 3.48% vs 20.44%; 1.00: 6.45% vs 38.70%.
  Real runs sit near 0.7. The old gate at dx/eps = 0.33 was too fine to see it.
- Main gate worst case 4.73% -> 0.88%. Wedge profile spread across the band
  36% -> 8%, which is about the true level-set variation plus numerics.
- Equipartition is no longer a denominator (there is none) but survives as a
  printed diagnostic of how far the profile is from equilibrium; it remains the
  denominator for METHOD = "bracket", kept only so the gate can score both.

Separately: confirmed no absolute value anywhere in the kappa path. Curvature
does NOT change sign across phi = 0.5 within one interface, and should not —
the level sets of a curved surface are nested and all curve the same way
(analytically, an R = 200 um disc gives +4926 at phi = 0.03 rising monotonically
to +5076 at phi = 0.97). The field that flips sign at phi = 0.5 is
laplacian(phi) / d2phi/dn2, the inflection of the tanh profile. The old
eps_reg residue was proportional to phi'', which is why the earlier, broken
version appeared to flip.

---

## 2026-08-12 (later still) — Curvature was dominated by a regularization artifact

Jackson flagged the Curvature field on the wedge run
(`batch_2026-08-07__07.26.38_wedge_bc/2D_wedge_band_90deg__...`) as wrong: the
sign did not mirror between the ice block's left and right surfaces. He was
right, and the cause was the regularization, not the normal direction.

- **Diagnosis.** The two-term form `-L/G + (g.H.g)/G^3` with Tikhonov
  `G^2 = |grad phi|^2 + eps_reg^2` does not cancel between its terms. On a FLAT
  interface, where kappa must be 0, it leaves `-eps_reg^2 * phi'' / G^3` —
  zero at phi = 0.5, sign-flipped either side, divergent at the band edges.
  Measured on the wedge: -1.0e5 /m at phi = 0.03 against a real curvature of
  ~4.5e3. The residue is a function of phi, so it reads as "negative in air,
  positive in ice" at BOTH surfaces — which is exactly the failure to mirror
  that was reported.
- **Fix.** Factor G out: `kappa = -(L - n.H.n)/G`. A flat interface has
  L = n.H.n identically, so the bracket vanishes for any denominator. The unit
  normal `n = grad phi/|grad phi|` already points into the ice by construction;
  no sign convention needed.
- **Denominator from equipartition** (Jackson's suggestion), `|grad phi| =
  phi(1-phi)/eps`: analytic in phi, so it does not amplify noise where the
  measured gradient decays at the band edges. `PV_DENOM=gradient` switches to
  the measured gradient. The macro now prints the measured equipartition ratio
  (1.041 median on the wedge, so the assumption holds there).
- **eps is now a real input,** not a regularization knob — it sets the
  denominator scale, so kappa scales as 1/eps if it is wrong. Resolution order
  PV_EPS > EPS constant > `-eps` in the staged .opts > estimate off the data,
  and the source is printed every run.
- **The gate missed this** because it only sampled |phi-0.5| < 0.05, where the
  residue is zero by construction. Rewritten to score the WHOLE band against
  each level set's own radius, plus a flat-interface case that pins kappa = 0
  at every phi. Before: max error 283%. After: 4.73% (flat case exactly 0.00%).
- Diverging colormap now centred on zero; auto-rescaling to an asymmetric range
  had been putting white off-zero, compounding the misreading.

Wedge results after the fix: left surface uniformly -4583..-6246 /m (concave),
right surface uniformly +3036..+4243 /m (convex), no sign flip within either
band — the annulus geometry, as expected.

---

## 2026-08-12 (later still) — ParaView macros: phase isovolumes, GT curvature fields

- Added `scripts/paraview_macros/split_phases.py`: ice IsoVolume
  (`IcePhase` in [0.5, 1.01]) + air IsoVolume ([-0.01, 0.5]) on the active
  source. The isovolume half of `setup_movie_view.py`, standalone.
- Extended `scripts/paraview_macros/plot_rhovsI.py` with the Gibbs-Thomson
  correction removed from the solver on 2026-07-21, as a *post-processing*
  diagnostic: new `Curvature`, `RhoVS_I_GT` and `Supersaturation_GT` point
  arrays, with kappa = -div(grad phi/|grad phi|) rebuilt from the deleted
  `Curvature()` and evaluated via two passes of VTK's gradient operator.
  d0 = gamma*V_m/(R*T) pointwise. Nothing in the solver reads these.
- eps (for the regularization) and `-axisym` are auto-detected from the .opts
  the run script stages next to the data; the axisym mode is always printed,
  since the .vts itself cannot say, and getting it wrong halves every kappa.
- Added `scripts/paraview_macros/verify_curvature.py`, an analytic gate that
  runs the macro's own filter on synthetic logistic spheres: planar +/-1/R and
  axisymmetric +/-2/R. All four within 1.01% (near-axis 1.24%). The concave
  cases pin the sign — kappa must be POSITIVE on a convex grain or ripening
  runs backwards.
- Two real bugs the gate caught:
  - **Boundary ring.** kappa needs a second derivative, so VTK's one-sided
    stencil corrupts the outer TWO point layers, not one: 39% and 26% low on an
    analytic sphere, in planar runs as much as axisymmetric. Now repaired by
    replicating the first clean layer outward.
  - **Axis limit.** n_y/y is 0/0 on the axis; flooring the denominator was 13%
    off. Replaced with the exact limit H_yy/G (g_y vanishes there by symmetry).
- Also noted, for anyone writing a Programmable Filter: it execs in `__main__`,
  so its preamble star-imports `numpy_interface.algorithms` over the builtins
  (`max(a, b)` becomes `algs.max(a, axis=b)`) and rebinds `vtk`. Both files
  document it; the gate dodges it with underscore-prefixed globals.
- On the `phi0.325_0.5mm_T-20_s05` epsconv run the flat supersaturation is
  ~2e-15 (uniform T, rho_v initialized at rho_vs — no driving force at all)
  while `Supersaturation_GT` spans -4.4e-4 to +2.3e-2. That is the LSW
  ripening driver the 2026-07-21 removal took out, visible again.

---

## 2026-08-12 (later still) — ParaView macro to split ice/air isovolumes

- Added `scripts/paraview_macros/split_phases.py`: builds an ice IsoVolume
  (`IcePhase` in [0.5, 1.01]) and an air IsoVolume ([-0.01, 0.5]) on the active
  source, colours them solid, and hides the input beneath them.
- This is the isovolume half of `setup_movie_view.py` on its own, for when the
  two phases are wanted as pipeline objects rather than as a movie scene.
- Auto-detects the phase array name, and leaves the air volume invisible on 3D
  inputs where it would enclose the ice.
- Verified with pvpython on the `phi0.325_0.5mm_T-20_s05` epsconv run: 348k ice
  cells + 175k air cells vs 503k input cells — the overlap is the cells
  IsoVolume clips at phi = 0.5, so the two tile the domain.

---

## 2026-08-12 (later) — `--axisym` correction; the arms agree after all

- The fine arm's `neck_width.csv` had been extracted **without `--axisym`**.
  These are axisymmetric r–z runs, so the measured chord is the neck *radius*
  and the flag doubles it; every fine-arm width was half its true value.
- Corrected, the fine arm spans 9.3 → 51.1 µm (not 4.7 → 25.6). This withdraws
  the entry below: the arms differ by **1.9× at 32.8 µm, 1.2× by 51 µm**, not
  36–150×, and the fine arm *does* reach the experiment's starting width
  (15.05 h), so nothing needs extrapolating.
- The fine arm is above its own 31.6 µm floor over the compared range — the
  resolved arm the pair was built to produce. a = **0.283 ± 0.001**, inside the
  Demmenie band; the coarse arm (below its 60.1 µm floor throughout) gives
  0.229. Molaro's data gives 0.204 ± 0.053, so model and experiment do *not*
  agree on the exponent once the resolved arm is used.
- Rate offset vs Molaro: 152× (coarse), 156× (fine) — agreeing to 3 % across a
  3.6× change in ε, which is what marks it as the α_c choice, not a mesh effect.
- Rewrote `compare_mesh_pair.py` down to a single axes as asked: both arms, the
  Molaro points, a dotted power-law fit per arm, each simulation clock shifted
  so t = 0 lands where its own neck reaches 32.81 µm. No mechanism guide lines.
  Dropped the now-subsumed `meshpair_both_*` and `meshpair_aligned_*` sets.

---

## 2026-08-12 — Fine arm arrives: the mesh pair does not converge (WITHDRAWN — see above)

- Extracted the fine arm's neck curve (`neck_width.py`, 57 snapshots) and
  compared both arms against the Molaro −20 °C data.
- **The coarse mesh is not adequate.** At matched neck width the arms differ by
  36–150× in elapsed time, and re-zeroing at a shared neck does not collapse
  them — so it is not the coarse arm merely being ahead on one trajectory.
- The exponent is not converged either: equal over each arm's *own* range
  (0.19–0.21 vs 0.21–0.24), but 0.157–0.238 (coarse) vs 0.261–0.285 (fine) over
  the range they share. Refining ε moves the exponent toward 1/3; the fine arm
  lands inside the Demmenie band, the coarse arm does not.
- This supersedes 2026-08-11's headline: the coarse arm's agreement with the
  Molaro exponent, and the ~152× rate factor, are mesh properties. README
  updated where it previously said the opposite.
- Neither arm resolves its own neck (coarse 53.5 µm vs a 60.1 µm floor; fine
  25.6 µm vs 31.6 µm). The pair was expected to give one resolved arm, gave none.
- The requested alignment on the experiment's first neck (32.81 µm) works for
  the coarse arm (−7.74 h) and is impossible for the fine one — it tops out
  7.25 µm below that width, extrapolating to ~325 h (4× its run).
- New `analysis/compare_mesh_pair.py` (3-panel comparison + rate-ratio CSV).
- Fixed `--anchor-neck` in `fit_neck_growth.py`: it interpolated the anchor
  after the `t > 0` filter had dropped the t = 0 sample, which for a pre-necked
  experiment is the sample carrying the starting width — so it silently dropped
  the very dataset it was written to align. `Series` now keeps raw arrays.

---

## 2026-08-11 — mesh_pair coarse arm: exponent fits vs the Molaro −20 °C data

- Fitted the tangent-contact coarse run (79 h, α_c = 1e-3, ε = 0.87 µm) from
  `batch_2026-08-11__17.24.16_mesh_pair` against `molaro2019_fig11_T-20.csv`.
  a = 0.19–0.21 on all three fit forms, vs a = 0.18–0.25 for the data — inside
  the data's CI, at m ≈ 5, not Demmenie's m = 3.
- The tangent IC is the reason: it gives the run a physical clock zero, so the
  three forms agree instead of spanning 2x as they did on the pre-necked runs
  in `results/molaro_prenecked/` (a = 0.09–0.12 there).
- Recorded the caveats with the numbers: the whole curve sits below this arm's
  resolution floor √(12ε/R) = 0.346 (default protocol → no fittable window), so
  the fine arm settles it; the absolute rate is ~155x slow at α_c = 1e-3; the
  first ~15 samples are diffuse-interface relaxation off tangent contact.
- New `analysis/run_mesh_pair_fits.sh` (picks up the fine arm automatically) and
  `results/mesh_pair/` with three fit windows, both figures, and a README.
- Added `analysis/plot_neck_linear.py`: neck **width** vs time on linear axes,
  `w = A·t + C`, Molaro overlaid. A = 0.290 ± 0.025 µm/h over the shared width
  range (R² = 0.96); a line does *not* fit the full 79 h (R² = 0.77).
- Best result of the day: stretching the Molaro clock by one factor S = 152
  (elapsed time at equal neck size) puts the data on the model curve within its
  error bars — model vs experiment is a pure rate offset over 32.8–53.5 µm.
- The requested `w = A(t − t0) + C` is over-parameterized (t0 and C trade off
  exactly). Resolved it by anchoring: both clocks re-zeroed at a common neck
  width (32.81 µm; the model needs 7.74 h to get there from tangent contact),
  which fixes the origin from the data and leaves the one-parameter pinned form
  `w = A·t' + w_anchor`. A = 0.349 ± 0.027 µm/h model vs 52.91 ± 12.57 Molaro.
- That cross-validates the rate factor: pinned ratio 151.5× vs model-free
  elapsed-time ratio 151.8×, two independent routes to the same number. The
  free-slope 175× was an artifact of the data's truncated fit window.

---

## 2026-08-10 — Sintering growth exponent vs Demmenie et al. (2025)

- New target: Demmenie, Woutersen & Bonn, *J. Phys. Chem. Lett.* 16(8)
  2104–2109 (2025), doi:10.1021/acs.jpclett.5c00050 — two ~1 mm ice spheres at
  −3 °C in a box at ice-saturation, 2.5 h, giving r ~ t^alpha with alpha =
  0.29/0.33/0.30/0.26 (±0.01), i.e. Kuczynski m = 3, evaporation–condensation.
  That is this model's own transport route, and alpha is a *shape* observable,
  so it is independent of the ~50 % rate deficit against Molaro.
- Pulled `neck_width.py`, `plot_neck_convergence.py`,
  `calibrate_neck_geometry.py` and the Molaro validation CSVs out of the
  scratch quarantine.
- Added `postprocess/fit_neck_growth.py`. Reports three fit forms side by side
  (`d_free` = Demmenie's `C(t+t0)^a` with t0 free, `d_fixed`, Kuczynski
  `r^m − r0^m = Kt`) plus the local log-slope, because the exponent turns out
  to be mostly a property of the protocol: the same model curve gives a = 0.087
  over the solver's dense output, 0.078 at the data's sample times, 0.110 with
  t0 released.
- **Found `neck_width.py` could never read a snapshot.** Its local VTS parser
  called a `decode` helper it never imported; a bare `except Exception` then
  reported every NameError as "empty/corrupt file, likely an incomplete
  transfer" and the script exited 0 with a header-only CSV. Broke when pplib
  absorbed the decoder (a09f873) while the script sat in scratch/. Now
  delegates to `pplib.read_vts`, narrows the except, refuses to write an empty
  CSV.
- Added `-t_out_log N` (log-spaced snapshot cadence). Neither existing cadence
  spreads samples across decades, and one snapshot of the 9792×2671 sintering
  mesh is ~630 MB, so the budget is ~40 files. t0 defaults to `delt_t`, not
  `dtmin`: entries below the first accepted step are silently subtracted from
  the budget (`-t_out_log 8` gave 7 files before the fix).
- Stage-1 reanalysis (`studies/sinter_exponent/`, no compute): **the Molaro
  geometry cannot resolve an exponent at all.** The neck fillet `rho ~ r²/(2R)`
  is only resolved above `r/R >= sqrt(12·eps/R)` = 0.22 there, and the whole
  dataset spans 0.19–0.38 — a quarter decade sitting on the floor, over which
  1/3 and 1/7 are indistinguishable. The eps 0.60 and 0.86 µm arms have no
  fittable window whatsoever. Fix is bigger grains, not finer mesh: the floor
  falls only as sqrt(eps).
- Also: the Molaro *data* sits at a flat local slope of 0.185, between 1/7 and
  1/5, so it does not show Demmenie's exponent either — consistent with their
  claim that the 1/3-to-1/7 literature scatter tracks humidity control. And the
  model/data gap is far smaller on the r0-subtracting Kuczynski form (m = 5.32
  vs 4.04) than on the naive one (11.5 vs 5.4).
- Added five opts files: strict/coarse Demmenie arms (1 mm spheres, exactly
  tangent, `-ic_grain_union 1` — the additive IC would open with a spurious
  eps-dependent bridge), their shared −3 °C experiment file, and the Molaro
  pair restarted from tangent contact with an 8 h experiment. IC verified at
  the full pilot mesh: TOT_ICE = 1.047e-9 = the analytic two-sphere volume.
- Not yet run. Pilot batch is `studies/sinter_exponent/pilot_batch.txt`
  (~$5); production strict arm ~$60–110, gated on the pilot showing the neck
  climbs past r/R0 ≈ 0.15.

---

## 2026-07-31 — Merge effective_thermal_cond in; k_eff becomes an in-line diagnostic

- Merged `projects/effective_thermal_cond` into this solver. k_eff is now
  computed during the time loop (`-keff 1`) on a cadence independent of field
  output (`-keff_freq` / `-keff_t_interv`), because a snapshot is hundreds of MB
  while a k_eff sample is ~200 bytes — the old coupling capped k_eff(t) at the
  snapshot count. `-keff_replay <dir>` covers finished runs and replaces the
  standalone binary, which is now marked superseded.
- New: `include/keff.h`, `src/keff{,_field,_cell,_solve,_sample}.c`. Guards
  hard-error on non-periodic meshes, `-geom_file`, `-axisym` and `dim < 2`.
- Renamed `NASA_types.h`/`NASA_main.h` → `enceladus_types.h`/`enceladus_main.h`;
  deleted dead `env_helper.c/h`; raised `TARGET_DOFS_PER_CORE` 50k → 80k.
- Deleted the write-only `alph[]`/`mob[]` Gauss-point arrays and standardised on
  one indexing convention, `point->index + point->count*point->parent->index`,
  documented at the top of `src/keff_field.c`. The read side is a PetIGA form
  callback, so a sequential counter was never an option there.
- Fixed `-ic_type ice_slab`, which built a circular blob of radius `Ly` rather
  than a slab and self-overlapped on a periodic cell.
- **The "iterative solvers are unreliable for this problem" claim was a bug**,
  not numerics: `IGACreateMat` overrides `MATOP_CREATE_VECS`/`MATOP_DUPLICATE`
  with IGA-aware versions, AMG's coarse operators inherit them without the
  composed IGA, and `PCGAMG` died in setup on every mesh. CG+GAMG now agrees
  with LU to all ten printed digits and is 17× faster at 322k unknowns.
- Verification suite in `studies/snow_thermal/verification/` — analytic gate,
  solver comparison, IC resolution study, figures, raw logs, README.
- Two measurement notes that matter for the study: on the production mesh rule
  the IC's volume-fraction error is `≈118·eps`, so the discretisation floor on
  the safety 0.5 vs 1.0 comparison is **0.024%**, not the ~0.2% first estimated;
  and the diffuse band (9.2·eps = 9.2 µm at safety 0.5, 18.4 µm at safety 1.0)
  exceeds the median pore throat (4.0–12.6 µm) in most shakedown packings, so
  throat closure is the mechanism to watch, biasing k_eff high at low porosity.

---

## 2026-07-27 — Project created from lunar_regolith_DSM

- Created `enceladus_DSM` as a verbatim copy of `lunar_regolith_DSM` (itself
  the renamed `sublimation_pf`), so both projects start from the same
  extensively-tested two-phase solver and diverge only as the two papers
  require.
- The previous `dry_snow_metamorphism` solver was **discarded**, not merged:
  it had a wrong latent-heat density (mixture `rho` instead of `rho_ice`),
  stale `xi_v`/`xi_T` (1e-5/1e-4 vs 1e-3/1.0), Libbrecht kinetics on by
  default, `eps` sized at 273.15 K on a 2.8x-too-coarse mesh, and `p=1/C=0`
  which is incompatible with `effective_thermal_cond`. Its final state is
  preserved at tag `archive/dry_snow_metamorphism-legacy`.
- The three-phase (ice/sediment/air) formulation is gone from both projects.
- `studies/snow_thermal/` moved here from the lunar project; it is this
  project's effective-thermal-conductivity study.

---
