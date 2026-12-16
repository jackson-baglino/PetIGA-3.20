# k_eff sintering campaign — record of work

Everything done and still planned, in order. Each finished item gives where its
data lives and one sentence on what it was and what came out of it. Written for
the manuscript: the methods and supplement should be reconstructible from this
page alone.

**Keep it current.** Update this file whenever a task finishes or a plan
changes, in the same commit. `TODO.md` stays the working checklist (checks,
thresholds, open questions); this page is the history.

**Path shorthand**

| | path |
|---|---|
| `GRP` | `/resnick/groups/rubyfu/jbaglino/simulation_outputs/enceladus_DSM` (permanent group storage) |
| `CAMP` | `GRP/keff_sintering_campaign` (every manuscript run since 2026-10-01; one folder per run `<geom>__<exp>/`, submission records in `stages/`) |
| `SCR` | `/resnick/scratch/jbaglino/enceladus_DSM` (**purged** — copy anything still needed to `GRP`) |
| `LOC` | `~/SimulationResults/HPC_results/enceladus_DSM` (local copies; `LOC/GPS` = `LOC/GrainPackingSintering`) |
| `REPO` | `projects/enceladus_DSM` |

---

## Done

### Model and method

- [x] **2026-09-22 — Audit of the 2025-09 temperature sweep.**
  Data: `LOC/unresolved_results/` (local only). Audit: `REPO/studies/keff_sintering/audit_unresolved/`.
  Nine old runs re-examined from their staged source. **Finding:** a hard-coded `beta_sub0` made the implied α_c rise 8.4× as ρ_vs fell 8×, so their "k_eff is temperature-independent" result was forced by construction. The runs were discarded and α_c is held constant at 1e-3 from here on.

- [x] **2026-09-22/23 — Tensor conductivity law (`-keff_interp tensor`).**
  Verification: `REPO/studies/keff_sharp_limit/verification/` (planar slab) and `REPO/studies/keff_sharp_limit/disk/` (cylinder array). Write-up: `effective_thermal_cond/docs/tensor_conductivity_law.tex`.
  The law is arithmetic along the interface and harmonic across it. **Finding:** it removes the diffuse band's O(eps) bias (slab error 59% → 4e-7; cylinder +1.2% → +0.006%). It is the default from 2026-09-23. Prior art: Nicoli, Plapp & Henry 2011, still to be cited in the .tex.

- [x] **2026-09-23 — Periodic IC stretch fixed.** Code only (`FillIC1D/2D`).
  The benchmark ICs were stretched by (N+1)/N on periodic axes. The packings were never affected.

- [x] **2026-09-24 — Disk f-sweep (36 runs).**
  HPC: `SCR/batch_2026-09-24__14.23.15_keff_disk_fsweep/` (location not verified). Local: `LOC/GPS/batch_2026-09-24__14.23.15_keff_disk_fsweep/`. Analysis: `REPO/studies/keff_sharp_limit/disk/analyze_fsweep.py`, `fsweep.png`.
  Single ice cylinders, 6 radii × 3 eps/R × 2 laws. **Finding:** the arithmetic-law error grows with solid fraction (+1.9% at f = 0.05 → +38.6% at f = 0.50), while the tensor law stays under 1%.

- [x] **2026-10-01 — Grain-size scaling (no runs).** `REPO/studies/grain_size_scaling/` (script, CSV, figure, README).
  An R_ave sweep from 0.05 to 500 µm through the campaign's sizing code. **Finding:** the mesh is scale-free (Nx = 2829 at every size, since eps = R/50 and L = 40R), and so is the cost (~$3–4 per run) while the run stays attachment-limited (R ≪ L* = 139 µm). Simulated time scales as R² (30 d → 7.6 s at 0.1 µm). Below ~1 µm the model's physics fails (Knudsen vapour transport and gas conduction, dominant surface diffusion), not its cost.

### Pilot, replay and REV checks (φ 0.325, −20 °C)

- [x] **2026-09-16 — Pilot: 4 seeds, L/R 40, 30 d, arithmetic law.**
  HPC: `SCR/batch_2026-09-16__13.16.11_pilot_keff/`, plus the resume legs in `SCR/packing_2D_pilot_phi0.325_…_seed<N>_…/`. Local: `LOC/GPS/batch_2026-09-16__13.16.11_pilot_keff/`.
  First full sintering → k_eff trajectories. **Findings:**
  - Leg 1 ran at the old flat `-dtmax 200`, which inflated the step count about 18×. This led to the derived `dtmax = 1.09·τ_sub` and to the corrected cost model.
  - Seed 2 lost ranks to a node fault (`Slurmd could not connect IO`) and has no 1-day baseline.
  - The data exist only on scratch.

- [x] **2026-09-18/21 — rev64: L/R 64 REV check, 4 seeds.**
  HPC: `SCR/packing_2D_rev_phi0.325_Rave50um_LR64_seed<N>_L3.2mm_…/` (jobs 3015847, 3264514–3264517). Local: `LOC/GPS/rev64/` (all 4 seeds, with `k_eff.csv`) and `LOC/rev64/`.
  These were the first runs on the derived dtmax throughout. **Findings:**
  - 30 d took 371 steps, 2 h 19 min at 615 ranks, ≈ $17: the basis for the corrected cost model.
  - A k_eff sample took 4 s.
  - Seeds 2–4 have not been analysed yet (open item).

- [x] **2026-09-24 — Stage 1: pilot replay under the tensor law (8 jobs, $43).**
  HPC: `SCR/batch_2026-09-24__12.18.18_keff_replay/` (location not verified); the tensor CSVs were merged into the pilot run folders. Local: `LOC/GPS/batch_2026-09-24__12.18.18_keff_replay/`. Analysis: `REPO/studies/keff_sintering/coefficient_fix/`.
  The stored pilot snapshots were re-solved for k_eff; no new simulation. **Finding:** the sintering-driven k_eff rise from day 1 goes from +15.8% (arithmetic) to +28.8% (tensor), ×1.83. The arithmetic law read k_eff(0) 71% high on tangent grains.

- [x] **2026-09-28 — RVE and anisotropy check from existing data** (no new runs).
  Results: `REPO/studies/rve_anisotropy/` (README, CSVs, figures).
  Contact fabric and y-seam analysis of all 42 packings on disk. **Findings:**
  - L/R 40 is adequate for k_iso and SSA.
  - k_xx > k_yy (≈ 1.09) comes from the drop-and-roll rule, not the domain size. The `packing_design` README has it backwards.
  - k_xy is a zero-mean finite-size fluctuation.
  - The y-seam is a contact-poor generator artifact. This led to the seam gate, and the 3×3-superdomain idea was rejected.

### Warm-end temperature batch

- [x] **2026-09-25/27 — Batch 2: φ 0.325, seeds 1/3/4 × −20/−15/−10 °C, 9 runs, k_eff every step, $342.**
  HPC: `GRP/batch_2026-09-25__18.06.50_keff_T_warm/`. Local: `LOC/GPS/keff_T_warm_phi0.325/` (overlays in `compare/`).
  **Findings:**
  - The time-step check passes: the dtmax-200 pilot and the dtmax-8526 rerun agree to 0.01%.
  - **Temperature is a pure time rescaling** in this attachment-limited model. k(SSA) is the same at every T to < 0.5%, and the rate equals the τ_sub ratio.
  - Sampling k_eff at every step was the cost driver (50–84 s per sample).

### Packings

- [x] **2026-09-28 — Seam gate and porosity-salted seeds in the generator.** Code: `REPO/preprocess/generate_packing_gravity.py`.
  `--min-seam-contact 0.76` rejects packings with a contact-poor y-seam. Seeds are salted by porosity so streams are independent.

- [x] **2026-09-28 — First production packings (gated), φ 0.275–0.475 × 5.**
  `REPO/inputs/packings/keff_LR40_gated/` (seeds 301–905).
  Built with every homogeneity gate on. **Superseded** on 2026-10-01 (option B, below). Kept because the first 3a ran on them and batch_rve measures the gate effect with them.

- [x] **2026-09-28 — Deposition movie and storyboard.**
  Local: `LOC/GPS/presentation/`. Script: `REPO/postprocess/make_deposition_movie.py`.
  A replay of one packing's build, verified against `grains.dat` to 5e-16 m. **Finding:** the seam relaxation moves grains up to 1.2 R, reaching about 30% of L (open item: correct the generator's comment).

- [x] **2026-09-30 — Convergence-study packings, L/R 20–80, ungated.**
  `REPO/inputs/packings/rve_phi0.325/` (26 packings). Script: `REPO/studies/keff_sintering/make_rve_packings.sh`.
  **Finding:** the first build switched void gates with size and confounded the two (z_band jumped at the switch). The ungated rebuild shows z_band converged from L/R 30 (3.47–3.53), and that the gated production set sat about 5% low (3.32 vs 3.48).

- [x] **2026-10-01 — Production packings rebuilt ungated (option B), φ 0.275–0.475 × 5.**
  `REPO/inputs/packings/keff_LR40/` (seeds 1601–2005; `packings_summary.csv`). Script: `REPO/studies/keff_sintering/make_packings.sh`.
  Only the seam and percolation gates are on (percolation is off at 0.475). **Findings:**
  - z_band at φ 0.325 is 3.46, matching the converged ungated value.
  - Seed-mean z_band rose 0.14–0.20 at φ ≤ 0.375 and was unchanged at 0.425/0.475.
  - φ 0.475 now percolates in both axes in 4 of 5 packings (1 of 5 gated): the old gates also favoured disconnected packings there.

### Shakedown, cadence and allocation

- [x] **2026-09-28/29 — Batch 3a shakedown (first): 7 runs on the gated packings, $195.**
  HPC: `GRP/batch_2026-09-28__13.50.25_keff_3a_shakedown/`. Local: `LOC/GPS/keff_b3a_shakedown/` (overlays in `compare/`).
  One packing per φ at −20 °C, plus φ 0.325 at −5 and −40 °C. **Findings:**
  - Every correctness check passed: health, opening frame, mass.
  - The T collapse holds to 0.06%.
  - k_iso falls monotonically with φ (0.86 → 0.31 W/m/K at 30 d).
  - At φ 0.475 (ice percolating in y only) k_xx rose +6% against +26% for k_yy.
  - Every-5-step k_eff sampling gave visible corners, which led to the SSA trigger.
  - 401 ranks was no faster, which led to the scaling test.
  - Kept as the shakedown record; not pooled.

- [x] **2026-09-29 — SSA-triggered k_eff sampling.** Code: `REPO/src/keff_sample.c`. Mirror and checker: `REPO/studies/keff_sintering/predict_cadence.py`.
  k_eff is sampled at every 0.1% drop in SSA after 11 τ_sub, every 5 steps before that, and at least every 20 τ_sub. **Finding:** the maximum error is 0.02% of the plotted range, 60× below the smallest real kink, with about 308/179/46 samples per run at −5/−20/−40 °C.

- [x] **2026-09-29/10-01 — DoF/core scaling tests.**
  HPC: test 1 `GRP/batch_2026-09-29__*_scaling_*/`; test 2 `GRP/batch_2026-09-30__*_scaling_*/`. Local: `LOC/batch_2026-09-29__scaling/`. Results: `REPO/studies/keff_sintering/scaling/README.md`, `scaling.png`.
  Restarts of a 3a run from day 10 at 20k–400k DoF/core. **Findings:**
  - The phase-field step does not strong-scale, so fewer ranks are cheaper.
  - The k_eff solve is 15–30× slower at ≥ 8 nodes (communication).
  - Cost is flat (±10%) from 61 to 161 ranks.
  - **Chosen: 200k DoF/core = 121 ranks = 4 nodes** (≈ $3.85 per −20 °C run, ≈ $12 per −5 °C run).
  - Jobs are capped at 6 nodes (`MAX_NODES_PER_JOB`).

- [x] **2026-09-30 — Memory sizing.** Code: `REPO/scripts/lib/alloc.sh` `mem_per_cpu`.
  The 61-rank jobs were OOM-killed at 1 GB per core. The fitted model is peak = 0.20 GB + 2.35 GB/MDoF per rank + 8 B × total DoF, requested at 1.5× that. That gives 2G for production runs and 4G for L/R 80. Memory is not billed.

### Infrastructure

- [x] **2026-09-28 — Production submit script and stage files.** `REPO/scripts/HPC/submit_keff_production.sh`, `REPO/studies/keff_sintering/batch3*.txt`, `batch_rve.txt`.
  One script owns every run option; stage files list runs only. It refuses an uncommitted or unpushed tree.
- [x] **2026-10-01 — Per-run time limits.** `submit_keff_production.sh` (`time_limit_for`), `submit_batch.sh` (per-job `--time`).
  The jobs had sat on Priority for over 24 h. **Finding:** `sshare` showed `rubyfu` at 1.5× its fair share (`LevelFS` 0.66), 98% of it this campaign's usage. Jobs now ask about 2× their predicted wall time instead of 24 h, so the scheduler can backfill them: −5 18 h, −10 12 h, −20 6 h, −30/−40 4 h, scaled up for the L/R 56/80 meshes (8 h / 16 h).
- [x] **2026-10-01 — One campaign folder and per-stage download.** `CAMP/`; `REPO/scripts/HPC/fetch_stage.sh <stage file>` downloads a stage in one rsync.
- [x] **2026-09-26/30 — Figure pipeline.**
  - `plot_keff.py` and `compare_keff.py` make the per-run and per-batch k_eff plots.
  - `plot_keff_snapshots.py` makes the manuscript snapshot figures.
  - Movies open on the t ≥ 1 s frame.
  - One normalization everywhere: k_eff,0 and SSA_0 at the first sample with t ≥ 1 s.

- [x] **2026-10-02 — Timestep ceiling raised from 1.09·τ_sub to 2·τ_sub.**
  Data: `~/SimulationResults/lunar_regolith_DSM/scratch/batch_2026-10-01__{14.25.24_dtmax_small,14.52.38_dtmax_sinter,15.49.53_dtmax_ripen}` (local only). Tables: `projects/lunar_regolith_DSM/studies/contact_angle/velocity_plan_2026-10-01/README.md`.
  A six-rung ladder (0.8–40·τ_sub) in the lunar solver (same `src/`) on channel growth, a sintering pair and a ripening pair, all at −20 °C, α_c = 1e-3. **Finding:** 2·τ_sub agrees with 0.8·τ_sub to ≤ 0.1 % in every measure; 5 is within 1 %; 10 is 2–4 % slow; 20–40 are 10–30 % slow, always stable. `snow_T*_30d.opts` and `generate_study_opts.py` now use 2·τ_sub. **Caveat:** runs finished before this date used 1.09·τ_sub; the ladder says the two are indistinguishable but it was not run on a packing. The early k_eff cadence (`-keff_freq 5`, every 5 steps) is step-based, so it samples about half as often in time before 11·τ_sub.

- [x] **2026-10-04 — dtmax check on a packing: PASS.** `REPO/studies/keff_sintering/dtmax_check/`. The gated seed301 packing at −20 °C, run at 1.09·τ_sub (first shakedown) and at 2·τ_sub (3a rerun, job 3774294). **Finding:** SSA(t) agrees to within 0.21%, k_iso(t) to 0.13% and k_iso(SSA) to 0.08%, in 240 steps instead of 367. All 2·τ_sub runs stand.

- [x] **2026-10-04 — dtmax capped at 0.2 d for −30/−40 °C.** `REPO/preprocess/generate_study_opts.py` (`DTMAX_CAP_S`), `snow_T-30/-40_h1.00_30d.opts`.
  The 3a −40 °C k_eff(t) curve had visible corners. Two causes: k_eff every 5 steps before 11 τ_sub (= 7.7 d at −40 °C), and steps of about 1.1 d (2·τ_sub = 1.4 d). At −20 °C steps are 0.18 d. **Change:** dtmax = min(2·τ_sub, 0.2 d), which binds only at −30/−40 °C and gives them the −20 °C time resolution, for about +$1 per run. Seed1701 at −40 °C is rerun in 3c, and its 3a copy is moved to `superseded_*`.

- [x] **2026-10-04 — Porosity-series figures.** `REPO/studies/keff_sintering/phi_summary.py` → `LOC/keff_sintering_campaign/compare/phi_summary/T-20/` (`phi_trends.png`, `seeds_by_phi.png`, `anisotropy_time.png`, `phi_trends.csv`).
  **Finding:** k_iso scales as SSA^−0.80 to SSA^−0.83 for φ ≤ 0.325 after 11 τ_sub; the exponent weakens to −0.67 at φ 0.475. The anisotropy is set almost entirely by the initial packing: it shifts once during the first day, then drifts only slowly. Seed1601 (φ 0.275) is a low outlier in absolute k. Also added `rve_convergence/kxy_vs_L.py`: k_xy is a zero-mean fluctuation whose RMS falls from 7.9% at L/R 20 to 3.1% at L/R 80.

- [x] **2026-10-14 — Porosity series against Calonne's density fits.** `REPO/studies/keff_sintering/calonne_compare.py` → `LOC/keff_sintering_campaign/compare/calonne/T-20/` (`calonne_density.png/.pdf`, `calonne_compare.csv`).
  **Finding:** our densities are 482–665 kg/m³, mostly above the 2011 fit's 100–550 range. Above ~450 kg/m³ the 3D 2019 formula exceeds the 2D Hashin–Shtrikman upper bound, so absolute k cannot be compared across 2D/3D. At 30 d our k_iso is 0.50–0.72 of the 2019 value and still rising; no plateau within 30 d.

- [x] **2026-10-04 — Four snapshot PNGs for every run.** `REPO/scripts/lib/select_snapshots.sh` (each job marks t = 0, t_final/3, 2 t_final/3 and the last snapshot in `.rsync-snapshots`), `fetch_stage.sh` (downloads those four `sol_*.dat` by default; `--no-snapshots`), `REPO/postprocess/render_snapshots.py` (renders locally after the fetch into `<run>/plots/snapshots/`; `--no-render`).
  The PNGs are about 3080 px at one pixel per element, 2–3 MB each (L/R 80: ~11 MB). The download is about 0.8 GB per L/R 40 run. Rendering on the HPC was considered: it would mean a 1-core follow-on job, since SLURM cannot release a running job's cores, or holding 121 cores for a minute in-job (3–5% of a run). Local rendering was chosen because it needs no HPC Python.

### Molaro 2019 grain-pair validation (manuscript Fig. 3; separate study)

- [x] −20 °C round 2: local `LOC/GrainPairSintering/batch_2026-09-08__17.20.46_molaro_T-20_round2/`. −5 °C: `LOC/GrainPairSintering/batch_2026-09-29__10.01.06_molaro_T-5_round2/` and `LOC/GrainPairSintering/molaro_2D_…_T-5pair_…_h0.99674_2h_…/`. HPC: scratch, exact path not recorded. Study: `REPO/studies/molaro_2019/`, figures in `studies/molaro_2019/manuscript/`.
  Two grains sintering, compared with the Molaro cryostage data. **Finding:** the model reproduces the neck-growth exponent and about 50% of the rate (the vapour share); the remainder is surface diffusion, which the model doesn't include.
  - A −5 °C run timed out and exposed a destructive restart, which is now fixed (resume in place).

---

## In progress

- [x] **2026-10-07 — Stages 3r (9 redo runs) and 3f (40 runs, seeds 4–5): the matrix is complete, 125 runs.**
  - **Data:** HPC `CAMP/<geom>__<exp>/`, records `CAMP/stages/batch3r_redo__2026-10-06__09.20.28/` and `batch3f_seeds45__2026-10-06__09.20.40/`. Local `LOC/keff_sintering_campaign/` (full snapshots for seed 1701 −20 °C and seed 1704 −10 °C); old copies of the nine redone runs in `superseded_before_3r/`. Logs of this pass: `compare/logs_2026-10-07/`.
  - **Health:** all 49 completed; 0 failed k_eff solves in 125 runs; no NUL bytes, no stall markers; the sample schedule matches the solver on 124 of 125 (one off by one sample). φ 0.425 seed 1902 at −40 °C, which hung twice, ran through. One run (φ 0.425 seed 1905, −40 °C) ends at 29.66 d, the final-step rollback quirk.
  - **Time resolution:** worst corner 1.5% of the plotted range on a matrix run at −20 °C (was 10–13% on the six 3a runs), 0.13% at −40 °C.
  - **Temperature collapse, 100 paired runs:** k at matched SSA within 0.27%; rate within 4.1% of the τ_sub ratio. Unchanged from 59 pairs.
  - **Rise day 1 → 30, five packings per cell (φ 0.275 / 0.325 / 0.375 / 0.425 / 0.475):** −40 °C 11.6 / 11.2 / 9.7 / 7.6 / 7.3%; −30 °C 19.2 / 18.8 / 16.6 / 13.8 / 12.9%; −20 °C 27.4 / 27.2 / 24.5 / 21.2 / 19.0%; −10 °C 36.9 / 38.0 / 34.2 / 31.0 / 26.7%; −5 °C 42.0 / 43.8 / 39.7 / 36.8 / 31.4%. The two lowest porosities remain tied within the packing scatter (±1–4 points) at every temperature. This replaces the 3-packing table of 2026-10-06.
  - **State law:** k ∝ SSA^−0.80 for φ ≤ 0.375 (per φ: −0.79, −0.82, −0.78, −0.73, −0.63); level k_r/k_ice = 1.370·exp(−5.01 φ), packing scatter 6.6%. Unchanged by the two extra seeds.
  - **Anisotropy (k_xx/k_yy at 30 d, −20 °C):** 1.02 / 1.02 / 0.91 / 0.79 / 0.64, as before.

- [x] **2026-10-07 — Demmenie-conditions run (saturated, equal grains, mirror domain).** Separate study; `studies/molaro_2019/TODO.md`.
  - **Data:** HPC `<out-root>/enceladus_DSM/batch_2026-10-06__09.21.04_demmenie_mirror/`. Local `LOC/GrainPairSintering/batch_2026-10-06__09.21.04_demmenie_mirror/` (14 GB, 102 snapshots; `measure_2026-10-07.log`).
  - **Result:** ran the full 100 h; the BC table shows the mirror; the grain radius holds (+0.06%), so the saturation condition works. Neck width 28 → 63 µm. **Exponent 0.19–0.23 depending on fit form and window** (free-t₀ power law 0.19–0.20 over the whole record, 0.22–0.23 above 40–50 µm; Kuczynski m = 5.1–5.3; local slope rising from 0.14 at 10 h to 0.21 at 100 h). That is below Demmenie's 0.26–0.33 and below the envelope-ODE prediction of 0.29–0.30. The local slope is still rising at the end, so the run may not have reached its asymptotic regime; not yet explained.


- [ ] **Batch 3a rerun** — first submitted 2026-10-01 at commit d7452d5 and cancelled while pending, because dtmax changed to 2·τ_sub on 2026-10-02. Resubmitted at the 2·τ_sub commit.
  - **What:** 8 runs on the option-B packings: one per φ at −20 °C (seeds 1601/1701/1801/1901/2001), plus 1701 at −5 and −40 °C, plus gated seed301 at −20 °C as the paired dtmax check against the first shakedown (1.09·τ_sub, same packing). Final options, 121 ranks, per-T time limits.
  - **Data:** HPC `CAMP/<geom>__<exp>/`, record in `CAMP/stages/batch3a_shakedown__<ts>/`. Local `LOC/keff_sintering_campaign/` (`fetch_stage.sh studies/keff_sintering/batch3a_shakedown.txt`).
  - **Check:** the 3a checks, plus `predict_cadence.py --check` on every run.
  - *Result (2026-10-04, all 8):* all reached 30 d (to within the final-step quirk below); health clean; all k_eff schedules match. dtmax pair PASS (see the dtmax check entry). φ 0.475 is stable. The seed1701 −5 °C run fits the T collapse: k at matched SSA agrees to 0.04%, with a time ratio of 3.85 against the τ_sub ratio of 3.79; 4 h 43 min, $6.85. The 3a + 3b + convergence round cost $164 in total.
  - *Partial result (2026-10-03, 3 of 8: φ 0.275 and 0.325 at −20 °C, 0.325 at −40 °C; jobs 3774288, 3774289, 3774293).* Local: `LOC/keff_sintering_campaign/` (per-run `plots/keff/`, overlays in `compare/batch3a/`, snapshot figure in the 1701 −20 run's `plots/keff/snapshots/`).
    - All reached 30 d. Health is clean, and the k_eff schedule matches the solver exactly on every run.
    - **2·τ_sub delivered:** 232 steps at −20 °C (368 at 1.09) in 1 h 42 min for $2.48; −40 °C took 52 min for $1.27.
    - **T collapse holds at 2·τ_sub:** k at matched SSA, −20 vs −40, agrees to 0.06%. The time ratio is 7.86 against the τ_sub ratio of 7.72, the same 1.8% offset the old 1.09 runs show (7.84). So the dtmax change moved the kinetics by < 0.3%. The direct same-packing dtmax check (gated 301) is still to come.
    - Rise from 11 τ_sub to 30 d: +24.6% (0.275) and +25.1% (0.325), against +25.9% / +25.0% on the gated packings.
    - Absolute k_iso at 30 d for 1701 is 5% below gated 301. 1701 has the lowest contact count of the new 0.325 set (z_band 3.22 vs 3.37), so this is one seed, not the recipe.
    - Anisotropy varies a lot by seed: k_xx/k_yy is 1.20 on 1601 against 0.86 on the gated 601, and 1601 has k_xy ≈ 12% of k_xx. Report anisotropy only as a seed mean.
    - **Found:** every-5-step sampling before 11 τ_sub left 3 samples across the first-day rise (corners in the k–time plots), so `-keff_freq 1` from 3b on. Also, the production manifest's run list was never written (a `grep` under `pipefail`); fixed.
    - At −40 °C only 19 steps fall after 11 τ_sub, all sampled. That's enough, because its k(SSA) path is the −20 °C path.

## Planned

- [x] **Convergence study** `batch_rve.txt` — done 2026-10-04. HPC `CAMP/` (L/R 20–80 runs plus gated 302–305). Local `LOC/keff_sintering_campaign/`. Results: `REPO/studies/keff_sintering/rve_convergence/README.md`.
  - **Finding:** the sintering rise is size-independent: 27.2 ± 1.0% at L/R 40 against 27.9 ± 1.3% at L/R 80. Absolute k_iso at L/R 40 is within the standard error of L/R 80 (+0.6 to +1.3% ± 4–5%). L/R 30 sits 13% high in absolute k, read as realization statistics; its rise is normal. The gated vs ungated packings differ by +1.6 ± 1.4 points in rise, which is not significant.
- [ ] (original plan) **Convergence study** `batch_rve.txt`: 26 runs, about $155.
  - **What:** φ 0.325, −20 °C, ungated L/R 20/30/56/80, plus the 5 gated L/R 40 packings. The L/R 40 point is production seeds 1701–1705, from 3a and 3b.
  - **Data:** HPC `CAMP/`. Analysis: `rve_convergence/analyze_rve.py`.
  - **Question:** is L/R 40 within the standard error of L/R 80? And how much did the old gates shift k_eff?
  - *Result:* —
- [x] **3b**, the rest of −20 °C — done 2026-10-04. HPC `CAMP/`, local `LOC/keff_sintering_campaign/` (per-run `plots/keff/`; overlays `compare/batch3ab/`; table `compare/summary/stage_summary.csv`; health `compare/health_check.txt`).
  - **Findings (−20 °C, 5 seeds per φ):**

    | φ | rise from day 1 to 30 d | k_xx/k_yy |
    |---|---|---|
    | 0.275 | 27.4 ± 2.3% | 1.02 |
    | 0.325 | 27.2 ± 2.3% | 1.02 |
    | 0.375 | 24.5 ± 1.6% | 0.91 |
    | 0.425 | 21.2 ± 2.5% | 0.79 |
    | 0.475 | 19.0 ± 3.2% | 0.64 |

  - The rise falls with porosity above 0.325, by more than the seed scatter.
  - **The anisotropy reverses** (k_yy > k_xx) above φ ≈ 0.35, against the contact fabric, and its scatter grows toward percolation. It is not explained by contact orientation or by ice chord length (`REPO/studies/rve_anisotropy/chord_anisotropy.py`, README). The amplification-near-percolation idea is open.
  - Health: 1–2 phase-bound rollbacks (retried at half dt) in 9 runs. One run had 5.3% CFL rollbacks.
  - **Quirk:** when the final step is rejected, the run ends up to 0.25 d early and the 30-day snapshot is lost. Data are unaffected.
  - Full snapshots checked for φ 0.475 seed2001, φ 0.425 seed1902 and L/R 80 seed1401: snapshot figures look right; vertical ice columns at φ 0.475.
- [ ] (original plan) **3b**, the rest of −20 °C (`batch3b_T-20.txt`): 20 runs, about $80.
  - **Question:** is the seed scatter smaller than the φ trend, and does k_xx/k_yy follow the contact fabric?
  - *Result:* —
- [ ] **Matrix reordered (2026-10-03):** 3c–3e run seeds 1–3 of each φ; seeds 4–5 at the non-(−20 °C) temperatures moved to an optional final stage 3f. Temperature is a per-packing time rescaling, so the −20 °C column (5 seeds) carries the seed means.
- [x] **3c, 3d, 3e** (seeds 1–3 at −30/−40, −10 and −5 °C) — done 2026-10-06. HPC `CAMP/`, records `CAMP/stages/batch3{c_cold,d_T-10,e_T-5}__2026-10-04__*`. Local `LOC/keff_sintering_campaign/` (overlays `compare/matrix/`; porosity figures `compare/phi_summary/T<T>/`; table `compare/summary/`; collapse `compare/collapse/`; corners `compare/kinks/`; four PNGs per run in `<run>/plots/snapshots/`). Cost: 3c $122 (about $57 of it duplicates), 3d $86, 3e $112, plus $17 in four hung jobs.
  - **Collapse holds at every porosity** (`collapse_check.py`, 59 paired runs). At matched SSA, k differs from the −20 °C run by at most 0.27%. The speed-up matches the τ_sub ratio to within 4%, with a systematic offset (+1.4% at −5 °C to −3.5% at −40 °C) that is the same at every φ.
  - **Reading the rise table:** the −40, −30, −10 and −5 °C columns use the same three packings per porosity, so an ordering between porosities that repeats across them is one comparison seen four times, not four confirmations. Only −20 °C has five packings.
  - **Rise from 11 τ_sub to 30 d** (seed means, φ 0.275 → 0.475): −40 °C 10.8 / 11.4 / 9.3 / 8.0 / 8.2%; −30 °C 17.9 / 18.6 / 16.3 / 13.8 / 14.3%; −10 °C 35.4 / 36.5 / 34.9 / 31.9 / 30.0%; −5 °C 40.6 / 42.3 / 40.9 / 38.4 / 35.7%.
  - **Time resolution** (`kink_check.py`): the largest corner in a k_eff(t) curve is 0.1% of the plotted range at −40 °C (0.2 d cap), 0.7–1.7% at the other temperatures (in the first day, during the ×1.33 time-step ramp), and 10–13% on the six 3a runs sampled every 5 steps. Those six are redone in `batch3r_redo.txt`.
  - **Double submission.** 3c was submitted at 09:32 and again at 10:09 on 2026-10-04. Run folders only exist once a job starts, so the second was not refused: 27 runs ran twice into one folder. 26 pairs ran one after the other (valid, the second overwrote the first). One pair overlapped by 7 min (φ 0.375 seed1801 −40 °C: one bad row).
  - **Hangs.** Three cold jobs stopped printing inside a Newton solve about 30 steps in and sat until the 3 h limit (φ 0.375 seed1802 −30 °C; φ 0.475 seed2001 −40 °C; φ 0.425 seed1902 −40 °C, in both of its jobs, so that run has no data). A hung job flushed stale rows into its sibling's `k_eff.csv` when killed. Cause unknown; none at −20 °C or warmer in 82 jobs.
  - **Guards added:** `submit_batch.sh` refuses a run already in the queue; the job cancels its solver step after 30 min without output (`STALLED_job<id>.txt`); `supersede_runs.sh` moves old folders aside for a redo.
- [x] **Sensitivity: eps ×2** — done 2026-10-06 (`REPO/studies/keff_sintering/eps_sensitivity/`, $1.48). **Finding:** from day 8 on the two widths grow k at the same rate (rise 8.1 vs 8.0%, 9.4 vs 9.6%, 8.8 vs 8.7%) and absolute k_iso differs by a constant 1.5–3.6%. The rise from day 1 is 9.3 ± 2.2 points higher at 2 µm, because the early transient is width-dependent (the unresolved-neck regime; τ_sub ∝ eps²). Do not quote "rise from day 1" as eps-independent. Open: one run at eps = 0.5 µm (~$40) would show whether the 1 µm early curve is converged.
- [ ] **3r redo** (`batch3r_redo.txt`): 9 runs, ~$26. Six 3a runs with every-5-steps early sampling, plus three damaged −40 °C runs. Queued 2026-10-06 with 3f.
  - *Result:* —
- [ ] **3f**, seeds 4–5 at −5/−10/−30/−40 °C (`batch3f_seeds45.txt`): 40 runs, ~$150. The collapse held, so these are not needed for the physics; queued 2026-10-06 at the user's call, to have five packings in every cell.
  - *Result:* —
  - *Result:* —
- [ ] **Pre-manuscript checks** (no new simulations):
  - rev64 seeds 2–4 analysis (already local);
  - φ 0.475 connectivity at the diffuse band;
  - the day-7.5 kink (batch 2, seed 1);
  - our anisotropy direction against measured snow;
  - the seam-relaxation comment;
  - the `packing_design` README correction;
  - the Nicoli 2011 citation;
  - the t = 0 normalization caption note.
- [ ] **Analysis** (stage 7):
  - k_eff vs SSA at fixed φ;
  - anisotropy from seed means;
  - per-snapshot metrics (Euler characteristic, chord lengths, D_eff);
  - ranking which factors matter most.
- [ ] **Optional:**
  - the k_eff solver benchmark (`solver_benchmark/`, replay only, low value now);
  - a portable `-march` build if a job hangs again.

## Not run / withdrawn

- **Batch 1** (`batch1_T.txt`, cold end on the pilot packings): no results recorded anywhere, so treated as never run. It was superseded by the batch 3 matrix on the gated and then option-B packings.
- **R_feat/R_ave = 1/50 and the eps-correction runs** (PLAN/ROADMAP): withdrawn, because they were sized against the arithmetic-law bias.

- 2026-10-25 — End of the early transient (`relaxation_end/`, from the eps 1/2 um pairs in `keff_sintering_campaign/`). **Finding:** widths disagree by 9.4 points in the rise to 30 d from a 1 d baseline (theta 11), 1.8 at theta 30, 0 from 8 d; theta 11 was only '1 d at -20 C', not a measured end of relaxation.
- 2026-12-03 — Figure build system and the Figure 6/7 candidates (`REPO/studies/keff_sintering/figures/FIGURE_SYSTEM.md`; batches `LOC/../EnceladusDSMFigures_2026-12-03/` (baselines) and `EnceladusDSMFigures_2026-12-03_2/` (all candidates) on the Seagate drive; no HPC runs). **Findings:** normalized from the opening frame, k_eff at matched SSA agrees across temperature within 0.272% over all 100 packing-temperature pairs over the full record (median 0.093%), the same as the old after-11-tau_sub number; the state-law exponent is -1.46 at theta_r 0, -1.19 at 2.8 and -0.80 at 30 (rms 0.027, 0.016, 0.0014), because the local exponent is about -2 before theta 3 and settles near -0.8 only from theta about 30, so no single power law spans the full record.
- 2026-12-10 — Figures 6 and 7 chosen for the manuscript (batch `EnceladusDSMFigures_2026-12-10/` on the Seagate drive; registry variants `6D_swapped` and `7B_t0_fit30`; no new runs). Figure 6 is option D with SSA against theta before k_eff against SSA. Figure 7 is the user's arrangement normalized at the opening frame with every sample shown, and the power law fitted only for theta >= 30, where the neck curvature is resolved by the mesh (free intercept). **Finding:** common exponent -0.788 over SSA/SSA_0 0.53-0.78, all 125 runs in the fits (25 at -40 C, at least 17 samples each in the window), the same slope as the theta_r = 30 normalization (-0.789), as it must be.
- 2026-12-10 — Every manuscript figure now normalizes by the initial value (opening frame), not at theta_r = 30 (batch `EnceladusDSMFigures_2026-12-10_2/` on the Seagate drive; Figures 1-4 never normalized at theta_r). Figure 6 at the opening frame: after 30 d k_eff/k_eff,0 is 1.64 (-40 C) to 2.11 (-5 C) and SSA/SSA_0 0.75 to 0.54. Code check: an independent refit from the raw files (`figures/tests/crosscheck_exponent.py`) gives -0.790 for theta >= 30 (figure -0.788); the whole-record fit through the opening sample is -1.35 raw (-1.46 resampled) and the theta < 3 transient -2.19, so the exponent change is the fitting window, not an error. The common exponent uses 75 runs (porosity <= 0.375, 15 at -40 C).
- 2026-12-16 — Supplementary figure from the advisor's sketch: five porosity 0.275 packings (seeds 1601-1605) initially and after 30 d at -5 C and -40 C, colored as Figure 5 (batch `EnceladusDSMFigures_2026-12-16/candidates/FigureS_temperature_*` on the Seagate drive; no new runs). Two versions, one supersaturation scale or one per temperature, for the user to choose; may replace Figure 5. **Finding:** in the same 30 d the -5 C packings reach a sintering age of about 1251 against 43 at -40 C (tau_sub 29 times longer at -40 C) and keep 54% against 73% of their surface area; the pore supersaturation range is nearly the same at both temperatures (limits 0.33 and 0.30 x 1e-4), so the two versions look almost alike.
