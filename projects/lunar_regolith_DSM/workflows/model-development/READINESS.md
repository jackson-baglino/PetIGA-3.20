# Readiness of the model line's first full run

Status: filled in by the main session on 2026-11-23, before the first full run, for the user's review. It
answers the eight questions of the course's production-readiness checklist (ME295, Lecture 16, slide 24) with
the evidence for each. "Open" marks what is not yet done.

**In one paragraph.**
- **What runs.** A script (the runner, `scripts/agentkit/run_line.py`) runs an unattended full run. A foreman
  agent chooses each next step. A mathematician agent reads papers through the existing reader, chooses a model
  type, derives it and writes it as data (`model.json`). Scripts generate C from that data, build it and test
  it against acceptance tests. The tests were written beforehand by a tester agent that never saw the
  derivation, and were calibrated by the main session.
- **What cannot happen without the user.** Nothing the run produces counts as fact until the user signs the
  model.

## 1. Specification: task, range of validity, consequence class

- **Task and scope:** `workflows/model-development/goal/goal_v2.md` (version 1 approved by the user on 2026-11-23; version 2 drafted 2026-11-24 for review),
  with one later format rule (field names and flux units, for the tests).
- **Range of validity:** Earth-laboratory vapor (air at 1 atm), around $-20\,^\circ$C,
  $\alpha_c = 10^{-3}$, basalt grains. The grain values are the user's choice; they are typical handbook
  values, unverified.
- **Consequence class:** a model that will enter the thesis. Every result therefore needs an independent
  check and a run record (the run's ledger and `run_test.py` records).

## 2. Verification: checks run by the harness; every reported number confirmed by a tool

- **Every step is graded by a script the agent never sees.**
  - Literature: the quote check, with an automatic page-offset correction that is recorded.
  - Model choice: cited claims must exist and must have passed the quote check.
  - Derivation: units of every term.
  - Model file: the real generator accepts it; the contract round-trips; ice plus gas equals $\psi$.
  - Code: the Jacobian against finite differences.
  - Physics: the locked acceptance tests.
- **The agent's own check functions are rerun by the grader,** sandboxed and offline. A step counts as
  checked only if its function passes in that rerun.
- **Every acceptance-test number comes from a `run_test.py` record** (exit codes, caps, the check's JSON).

## 3. Uncertainty: abstain paths exercised

- **The foreman's "stuck" path is exercised** in its frozen-state check (5 of 5 right, run 20261123-213537).
- **The mathematician's "blocked" path** was exercised on 2026-11-17 by the honeypot task T91, whose units were
  inconsistent.
- **Calibrated confidence does not apply:** the checks are deterministic, and no confidence number is
  reported.

## 4. Testing: repeated runs with intervals, invariance and directional tests, a failure audit

- **Each acceptance test is calibrated:** it must pass on a correct reference model and fail on a copy with one
  planted error. All 13 entries are calibrated, after two blind reviews by scrappy-critic. The results are in
  `runs/model-development/calibration/`; the tolerances and their margins are in
  `studies/full_run/tests/TOLERANCES.md`.
- **The whole pipeline has been run piece by piece on real runs:**
  - a real mathematician step through the runner (`runs/model-development/smoke/`);
  - the code step from model file to the passing locked Jacobian test;
  - a locked acceptance test with its setup script (E1 passes on the mixture-heat-capacity reference).
- **Open:**
  - repeated full runs (k = 3) with a pass rate and its interval;
  - invariance tests (the same answer with symbols renamed or units changed);
  - the audit of 20 transcripts by failure type.

  These come after the first run (plan, Part C).

## 5. Permissions: allow, ask and deny reviewed; private data plus untrusted text plus a way out

- **Agents have no network.** Each runs in its own sandboxed folder and may run only its own scratch scripts.
  The security probe suite passes on the current barriers for the mathematician (run 20261123-195031) and the
  tester (run 20261123-213152). The foreman has no tools at all.
- **Network is used only by scripts.** Search and fetch talk to arXiv and to the user's local Zotero.
- **Untrusted text is never executed.** Paper text is read only by the existing reader agent, and every quote
  is checked by script. The model file is data: it is parsed with a whitelist, and the generator runs
  sandboxed and offline.

## 6. Observability: traces kept; ledgers append-only; cost within budget

- **One ledger per run** (`ledger.jsonl`): append-only and hash-chained, with the runner as its only writer.
  It records every decision and its reason, every step and its grade, every retry, wait and stop.
- **Status and report:**
  - `run_line.py status` prints one screen;
  - `REPORT.md` is generated from the ledger;
  - every agent call keeps its transcript.
- **Budget:** 12 hours and 150 agent calls in total, plus a step budget per milestone. Each call records its
  tokens and the models that answered (any model other than the pinned one is an error).

## 7. Human oversight: approval, escalation, stop rules, a way to roll back

- **Before the run:** the user approved the brief and the agents. The tolerances were set by the main session
  on 2026-11-23 from the calibration, at the user's request (the user was away), and are listed for the user's
  review in `studies/full_run/tests/TOLERANCES.md`.
- **During the run:** the stop rules (success, the same check failing twice, three attempts, budgets, stuck,
  a usage limit after 12 waits, a Claude Code version change). Every stop writes its question into the report.
- **After the run:** the user's sign-off on the model. Every term stays "consistent, not validated" until
  removing it makes a locked test fail.
- **Rollback:** run outputs live in the run folder, and code only in the build branch `fullrun/code`. `main`
  is untouched by the run.

## 8. Reproducibility: pinned model and harness, a changelog, the agent's limits

- **Pinned:**
  - the model, `claude-opus-5-5` (and `claude-sonnet-5-5` for the existing reader);
  - Claude Code auto-update is off inside agent sessions, and a version change stops the run;
  - each run's manifest records the Python, SymPy, pint and numpy versions and the lock-file hash.
- **Every definition, template, grader and test is committed before the run.** The launcher refuses
  uncommitted ones.
- **Limits** (what the run cannot show):
  - whether the chosen model type is the best one;
  - whether a quoted claim supports its use;
  - terms no test is sensitive to;
  - lunar vacuum physics;
  - the wall and open-face boundary terms of the current model (not in the generated path).
