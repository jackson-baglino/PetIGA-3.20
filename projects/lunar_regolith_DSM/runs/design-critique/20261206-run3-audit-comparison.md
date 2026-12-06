# Audit of model-line run 20261125-201254: three independent critics compared

Date: 2026-12-06. The main session wrote this comparison. The matching of findings across critics is the main
session's judgment, not a script's.

## How the audit ran

- Bundle: `runs/design-critique/bundles/run3_audit_20261206.md` (commit 2932da73). It holds the workflow design,
  the goal and brief, the foreman, mathematician and reader definitions, the runner, the locked tests, and the
  digest `runs/model-development/full-run/20261125-201254/audit/digest.md`, made by
  `scripts/agentkit/run_digest.py` from the ledger and git.
- Questions: `runs/design-critique/focus/run3_audit_20261206.md`.
- Critics: three runs of `scrappy-critic` (claude-opus-5-5), started at the same time by
  `scripts/design_critique/run_critique.py`. Each ran headless in its own empty folder with no memory, saw only
  the bundle, and never saw the others' output. Outputs:
  `runs/design-critique/20261206-run3-audit-{1,2,3}/critiques/scrappy-critic.json`.
- Counts: 25, 22 and 22 findings. Critical: 4, 3, 2. Major: 13, 14, 16.

## Where all three critics agree

| Finding | 1 | 2 | 3 | Checked by the main session |
|---|---|---|---|---|
| The tests that declared success were rewritten and relocked by the main session after the model failed them; the user never locked them (`by`: "provisional") | F1 | F1 | F1 | yes: the lock file's `by` field |
| A test verdict is not tied to the test version, and editing the tests does not reset earlier passes | F2 | F2 | F2 | yes: the runner clears test results only for a new model; `result.json` and the ledger store no test hash. The main session rechecked all 17 last passing runs with the current checks, and all 17 pass |
| No qualification of a test before it is locked; bad starts reached the agents as model failures | F14 | F11 | F10 | yes: the run's history |
| The agents had no diagnostic step, so the main session did every trace | F13 | F9 | F9 | yes: digest decisions |
| Graders were never run on a known-good model file, so grader faults showed up as model failures | F11 | F13 | F7 | inferred from the digest commits |
| The codegen Jacobian check passed models whose Jacobian was wrong at the tests' starts | F6 | F6 | F8 | not checked |
| The quote rule cannot source coefficients printed in equations or tables | F8 | F16 | F5 | not checked |
| A retry cannot see the attempt it fixes, and cited steps missing from the inputs cost whole steps | F9, F10 | F7 | F6 | not checked |
| The repeat and attempt limits key on the first 80 characters of the objective | F18 | F8 | F11 (related) | yes: `objective_key` in the ledger |
| Budgets were guesses: model 8 granted, 57 used; tests 40 granted, 140 used; literature and derivation over-provisioned | F15 | F12 | F12 | yes: goal file and digest |
| Every new model reruns all 17 tests in sequence | F16 | F17 | F17 | yes |
| Runner commits during the run voided the red-team check and caused a config stop | F19 | F18 | F16 | yes: digest stop list |

## Found by one or two critics

- The water check judges stored water by the model's own definition; the output fractions are held only to 50 %
  (critics 1 and 2, F3). Checked: `--out-tol 0.5` in the check arguments of the water tests.
- 341 of 342 questions were closed by the foreman, checked only for a brief-section label (critics 2 F5, 3 F14).
  Checked: digest count.
- The 60° and 120° wetting tests run at α_c = 1 at an interface width the resolution rule declares too coarse
  for α_c = 1 (critic 3 F3). Checked: both tests pass `--alpha-c 1.0`. At α_c = 1 the kinetic share is about
  37 % against the 10 % bound. The final angle is an equilibrium property, so the effect on the verdict is
  probably small; that is not shown. A rerun at α_c = 1e-3 would settle it.
- `REPORT.md` caveats are stale (critics 1 F23, 3 F19). Not checked.
- Main-session decisions are recorded as by "user" (critic 1 F20; critic 3 F15).

## The five changes, as each critic ranked them

| Rank | Critic 1 | Critic 2 | Critic 3 |
|---|---|---|---|
| 1 | qualify each test before lock | qualify each test before lock | lint test starts; user locks before the run |
| 2 | a probe (diagnostic) step kind | a diagnostic step kind | a diagnose step kind |
| 3 | grader qualification and a self-run structural pre-check | grader fixtures and a local lint for the mathematician | grader conformance suite and the mathematician's pre-check |
| 4 | budgets from data, test runs counted apart | runner retry context and repeat by signature | runner input validation and inheritance |
| 5 | runner bookkeeping fixes | settle the user's mid-run rulings in the brief before the start | budgets from estimates, pooled reserve, no-progress stop |

The first three ranks are the same in all three answers. Ranks 4 and 5 differ only in order, except that critic
2 puts the scientific rulings in the brief where the others put budgets (critics 1 and 3 name the rulings in their
fix text). All three warn that qualifying tests against the model under test would fit the tests to it, and
propose analytic or reference states instead.
