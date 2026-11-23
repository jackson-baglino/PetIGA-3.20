# CLAIMS.md: what the paper-2 simulations support

One place for every claim we may make from the runs: what it says, the numbers behind it, how it
was checked, and how sure we are. Run-level records stay in `RUNS.md`; this file cites them.
Started 2026-11-23 (session 6475a664). Update a claim when new runs or checks change it; mark a
withdrawn claim as withdrawn instead of deleting it.

## Grades

| Grade | Meaning |
|---|---|
| **A** | Agrees with a prediction made independently of the run (theory, reduced model), within a stated tolerance |
| **B** | Consistent pattern across several runs (with a control), no independent prediction yet, or only an order-of-magnitude one |
| **C** | One run, or suggestive only |
| **X** | Cannot be claimed: under-resolved, set by an initial-condition artifact, or the run stopped early |

Every number gives the script that printed it. Speeds: + toward x = L. In every gradient run
x = 0 is the warm end.

## Status by type

| Type | Plan questions | Runs used | State |
|---|---|---|---|
| 1 one cap | Q1-Q3 | 15 (batch_2026-11-13__10.01.07_type1, Seagate) | draft 2026-11-23, to review with the user |
| 2 several caps | Q4-Q5 | 14 | to do |
| 3 flat pore | Q6 | 10 (REPORT_type3) | to do (reported 2026-11-07) |
| 4 wedge | Q7 | 7 (REPORT_type4) | to do (reported 2026-11-07) |
| 5 throat | Q8-Q9 | 11, 600 d | to do |
| 6 constriction | Q10 | 19 | to do |
| 7 regolith pore | Q11-Q13 | 13 (v5) + 21 (7S) | to do |

---

## Type 1: one ice cap on a regolith wall

Runs: box 600 x 300 um, regolith wall on y = 0, cap of initial arc radius R0 = 25, 50 or 100 um,
started at 40 deg (water placeholder) and relaxing to the wall angle of 60 deg. Vapor sets:
**closed** (no vapor in or out), **ls** (x = 0 and x = L pinned at the local saturation of their
temperature), **dh** (isothermal, ends pinned at the same contrast as ls at G 20 or 50), **res**
(isothermal, both ends at 1 + d0/R0). Numbers: `studies/cryosuction/scripts/analyze_type1.py
<batch>` (fits over 10-90 % of each cap's life). Health: `postprocess/run_health.py`. Water
closure: `water_budget.txt` of each run.

**Q1. Which way and how fast does attached ice move in a gradient; does it depend on size and on
whether vapor can enter and leave; do the contact lines move together?**

| # | Claim | Evidence | Check | Grade |
|---|---|---|---|---|
| 1.1 | In a closed box the cap drifts toward the **cold** end, at a speed proportional to G and with no change in area. | v_com = +0.038 / +0.076 / +0.192 um/d at G 10 / 20 / 50 (R0 50), that is 0.0038 um/d per K/m in all three; isothermal control 0.000 um/d; area constant to 2e-4; closure <= 1.3e-11 kg/m (3e-5 of the ice). 4.6 um in 60 d at G 20. | Linearity in G (internal). No independent prediction of speed or direction. | **B** |
| 1.2 | The closed-box drift grows weakly with size. | v_com = 0.064 / 0.076 / 0.097 um/d for R0 25 / 50 / 100 at G 20. | None | **B** |
| 1.3 | With both ends at local saturation the cap does not drift as a whole: it **shrinks**, faster on its cold side, so its center moves toward the **warm** end at a speed proportional to G. | v_com = -3.48 (G 20), -8.68 um/d (G 50), ratio 2.49 (G ratio 2.5); cold contact line -5.1, warm -1.9 um/d (G 20, R0 50). 45x the closed-box speed at the same G. | Linearity in G (internal) | **B** |
| 1.4 | **The vapor boundary sets the direction**: the same cap in the same gradient moves cold-ward when no vapor can leave and warm-ward (by asymmetric loss) when the ends are held at local saturation. | 1.1 and 1.3 | As 1.1, 1.3 | **B** |
| 1.5 | Contact lines: in the closed box both move at the same speed for R0 25 and 50 (within 4 %); with pinned ends the cold one is 2.8x faster at G 20. | analyze_type1 v_cl columns | R0 100 closed (0.19 vs 0.0003 um/d) and the isothermal control (+-0.31 um/d) show the 40 -> 60 deg relaxation still moving the contact lines; closed-box contact-line speeds before ~10 d are not usable | **B** (R0 25, 50); **X** (R0 100 closed) |

**Q2/Q3. For the same vapor supply, does the local temperature decide whether the ice grows or shrinks?**

| # | Claim | Evidence | Check | Grade |
|---|---|---|---|---|
| 1.6 | With both ends at local saturation, the cap **disappears** whatever the gradient: the loss is set by its own curvature, not by G. | Gone at 11.3 d (G 20) and 11.1 d (G 50), R0 50; loss rate -42 / -43 um^2/d. Gone at 1.9 / 11.3 / 49.2 d for R0 25 / 50 / 100; 8.1 / 11.3 / 10.4 d at x = 100 / 300 / 500 um. Rates -39 to -63 um^2/d in all six runs. | Attachment + 1D diffusion estimate (in analyze_type1) gives -52 to -125 um^2/d: 1.3-2.6x the measured rate, too fast as expected (it leaves out the diffusion resistance near the cap). Supersaturation from the curvature of rho_vs(T) across the box is ~1e-7, against d0/R ~ 2e-5: negligible. | **B** (order of magnitude checked) |
| 1.7 | **Local temperature decides growth.** With the same pinned contrast at the ends, the isothermal cap grows 15x in 60 d, extending toward the humid end; in the gradient the cap disappears in 11 d. In the gradient the end values are only the local saturation, so they hold no excess for the ice; isothermal, the same contrast is a 5.8e-4 supersaturation at the source end. | dh-G20: A_end/A0 = 14.9, v_com -5.7 um/d; ls G 20: gone at 11.3 d. | dh-G20 health: Pi > 0.5 in 100 of 5679 steps (1.8 %); closure 5.2e-8 kg/m = 0.7 % of the final ice (11 % of the initial). No independent prediction of the growth rate. | **B** |
| 1.8 | The G 50 twin (dh-G50) as a number. | A_end/A0 = 7.5 at 30 d | Pi > 0.5 in 2590 of 5185 steps (50 %), Pi_max 16.5; closure 2.5e-7 kg/m | **X** (qualitative growth only) |
| 1.9 | Isothermal cap with both ends at 1 + d0/R0 (the planned unstable balance). | Area -40 % in 10 d | The cap was still relaxing from 40 to 60 deg, which raises its curvature at fixed area, so the ends were not at its balance value. The run does not test the balance. | **X** |

**Gaps (what would raise a grade)**
- 1.1-1.4: a reduced model of a cap on an insulating wall in a closed box (direction and 0.0038
  um/d per K/m) and with pinned ends. Without it, the direction reversal is an observation.
- 1.6: add the near-cap diffusion resistance to the estimate (2D spreading term) to see whether the
  factor 1.3-2.6 closes.
- 1.5, 1.9: start caps at the wall angle (60 deg) so contact-line speeds and the balance test are
  not mixed with the relaxation.
- Latent-heat cooling of the cap (plan M8) not measured yet.
