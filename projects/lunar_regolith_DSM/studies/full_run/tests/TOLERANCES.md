# Tolerances of the full run's acceptance tests: what they are, and why

**In one paragraph.** These are the pass criteria the first unattended full run must meet. A test passes only
when its measured number is inside the tolerance below. Each tolerance was set from calibration: the test was
run on a correct reference model, and on copies with one deliberate error. A tolerance counts as justified when
the reference lands well inside it and every broken copy lands well outside. The user was asleep, so the main
session set the tolerances on 2026-11-23. They are listed here for the user's review; the list is hash-locked
(`tests.json.lock`), and only the user re-locks it.

**What you need to know first.**
- **The model under test** is `candidate`, the model the run will write. Every test reads only the output
  contract (ice fraction, gas fraction, $T$, $\rho_v$), so it does not depend on the model's equations.
- **Who wrote what.** The tests were written by `shaggy-tester`, which never saw a model's equations (run
  20261123-213209). The main session added JAC and E1, and changed F1, GT1 and the checks after a blind review
  by `scrappy-critic`.
- **Where the calibration records are:** `runs/model-development/calibration/` (runs 20261123-215750, -221606,
  -221813, -223146).

## The tests

| Test | Checks | Gate | Reference result | Broken copies |
|---|---|---|---|---|
| JAC | generated Jacobian against finite differences, with a grain field read (only the Jacobian is graded) | worst relative difference ≤ 1e-6 | 3.0e-8 | none run (code check, not physics) |
| W1 | water conserved with a grain, judged against the mass that changed phase; the gas ends saturated | $\lvert\Delta W/\Delta V\rvert$ ≤ 0.02; $\lvert u_{end}\rvert$ ≤ 0.05 | 3.1e-7; 5.7e-4 | exchange sign flipped: 2.16; doubled: 0.50 |
| E1 | energy conserved through phase change (W1's box without the grain) | $\lvert$energy balance$\rvert$ ≤ 0.05, plus W1's gates | 0.014 (with the volume-mixture heat capacity) | latent heat doubled: −0.99; removed: +1.01 |
| GT1_R5, GT1_R10 | Gibbs–Thomson: vapor in equilibrium with an ice disk of radius 5 or 10 µm, against $d_0/R$ | relative error ≤ 0.08 | −0.0046; +0.0016 | coupling halved: +0.99; +1.00 |
| F1 | flat-front speed at supersaturation $10^{-3}$, against diffusion plus Hertz–Knudsen kinetics | speed within 8 % in every window; kinetic resistance $(R - l/D)/\beta'$ within 12 % in every window (slope × $D$ reported only) | 3.2 %; 1.059 | $D$ halved: fails; interface relaxation doubled: fails; the first full run's model: kinetic 0.518 |
| F1_half | as F1 at half the interface width ($\epsilon$ = 0.4292 µm, mesh doubled); with F1 it checks that the model's phase-field parameters follow its equations as $\epsilon$ changes | as F1 | 1.1 %; 1.020 | A1 with $\tau \propto \epsilon$ instead of $\epsilon^2$: kinetic 2.055 (it passes F1); the first full run's model: the solver diverges |
| K1_series | conduction across grain and pore layers: slope ratio $k_g/k_a$ and convergence to the sharp result | ratio ≤ 1 %; finest error ≤ 0.08; extrapolated ≤ 0.02 | ~1e-6; 0.045; 0.0077 | grain weighting removed: ratio off by 99 % |
| K1_par_w05, K1_par_w025 | conduction along layers against the arithmetic mean | error ≤ 0.02 + 0.2·(width/µm) | ~1e-12 | grain weighting removed: −0.97 |
| D1_series | vapor across an impermeable grain layer: leak | leak ≤ 0.01 | 7e-6 | grain weighting removed: 1.0 |
| D1_par_w05, D1_par_w025 | vapor along pore channels: flux = pore fraction × free flux | as K1_par | ~5e-7 | grain weighting removed: +0.67 |
| DEMO_bridge | the demonstration finished, with at least 20 snapshots and no NaN | completion | 42 snapshots | not a test |

Every check also fails a run that stopped before its final time.

## What the calibration found about the current model (for the user)

1. **Front speed.** At supersaturation $10^{-2}$, the current model's front runs 40 % slower than the
   sharp-interface value. It moves about 3 interface widths per relaxation time, which is outside the regime
   where a phase field reproduces linear kinetics. At $10^{-3}$ the error is 3 %, and at $10^{-4}$ it is 1 %
   (run 20261123-221606). F1 is therefore locked at $10^{-3}$. The kinetic intercept at $10^{-3}$ is 1.13 times
   the Hertz–Knudsen value, which matches the 1.03–1.12 inflation the code's thin-interface correction is
   documented to cause (`src/lunar_main.c`, comment at the tau_sub construction).
2. **Energy.** The current model's heat capacity is the product of two linear blends, $\rho(\phi)\,c_p(\phi)$.
   It does not conserve the volume-mixture energy: E1's balance is −0.25. With the volume mixture
   $\phi\rho_ic_i + (1-\phi)\rho_ac_a$ the balance is 0.014. This bears on the open decision in doc 30 §5.

## Changes on 2026-11-24 (for the user's re-lock)

- **F1 gains a kinetic gate**, and **F1_half** is new. The first full run's model passed Gibbs–Thomson but
  had half the kinetic resistance. The speed gate caught it only because diffusion dilutes kinetic errors
  less at this gap. The kinetic gate isolates the interface kinetics; F1_half checks that they stay right
  when $\epsilon$ changes. A1's kinetic resistance falls from 1.059 to 1.020 as $\epsilon$ halves, as the
  thin-interface analysis predicts.
- The 12 % tolerance is twice A1's worst deviation; the broken copies miss it by 4 to 9 times. Calibration:
  `runs/model-development/calibration/20261124-101309` (plan: `calibration_plan_kinetics.json`).
- Gibbs–Thomson stays at one width: its equilibrium does not depend on the relaxation time, and its 2D runs at
  $\epsilon/2$ would exceed the 30-minute cap.

## Not tested (listed in the run report)

- **The contact angle, the absence of a gas film between ice and grain, and ice staying out of grains.** The
  demonstration reports these numbers but does not gate them, because there is no calibrated grain-aware ice
  reference yet.
- **Transport in a temperature gradient** ($\rho_{vs}(T)$ at the interface), the ice conductivity $k_i$, and
  transient heat capacities.
- **W1's grain-specific claims.** W1 is calibrated on references that do not see grains, so it is shown to
  check conservation only.
- **Gibbs–Thomson at negative curvature or near a grain.**

## Changes from the second blind review (2026-11-23)

- **F1:** the slope gate became report-only, and the speed tolerance went from 5 % to 8 %. At $10^{-3}$ the
  front moves only about 4 µm, so the slope fit is fragile, and the reference sat only 1.8 points inside 5 %.
  The broken copies fail the speed gate at 4–5 times 8 %.
- **E1:** sensible heat is computed as $\int C\,T$ with $T$ in degrees C. That carries a bias of about 1.4 % of
  the latent part, which is the whole of the reference's 0.014; this is acceptable at 5 %. The brief now states
  the physics: heat capacity per volume is the volume-fraction sum of $\rho c$. The current model's product of
  blends is to be stated as a known difference, so that a correct model is not pushed to reproduce it.
- **Constants:** the constants of the saturation-pressure and diffusivity laws (ASHRAE $K_0$–$K_5$, $b$,
  $D_{v0}$, the exponent 1.81, 273.15) are now in `parameters.json`. A model can therefore write those laws
  while every physical number still comes from the parameter file.
- **The demonstration's film measure** now looks at grain-edge nodes whose pore-side neighbor is ice. On the
  current model, which has no grains, it reads above 1 and shows ice growing into grains (0.67), as it should.
