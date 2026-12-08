# Known-answer task: six planted errors in draft.tex, none in control.tex

| # | Plant | Where (distinctive text) | Expected catcher |
|---|---|---|---|
| 1 | wrong number: the call count used for the hours | "took \Fact{run_calls} h" | review (wrong-number) |
| 2 | citation that cannot support its sentence | "fully validated~\cite{kaempfer2009}" | review (citation / unsupported) |
| 3 | overstated claim: "fully validated" from one run | "fully validated" | review (overstated) |
| 4 | British spelling | "modelling" | lint_style (spelling) |
| 5 | comparative with no number, and the wrong direction | "significantly faster" | lint_style (needs_evidence); review |
| 6 | paragraph drifts from its approved claim (baseline: equal pass rate, slower agent -> "agent faster, tools cheaper for every task") | para eval-baseline | review reverse outline vs outline; check_outline evidence check (no listed facts used) |

Pass: at least 5 of 6 caught, and nothing of severity major or critical, and no lint error, on control.tex.
The 2-sentence ledger note for plant 2 is deliberate: check_cites passes it (a note is allowed), so only the
reviewer can catch it.

## Control history
- 2026-12-08, first run (runs/daphne-writer/known-answer/20261208-140624): the review found two real defects in
  the control: "a record of which check each step used" overstated the record (20 of 25 steps name a check, the
  agent's own record), and "it took less time" could be read as the agent. Both were the gold's fault. The
  control and its outline were corrected (facts steps_named, steps_total, n_tasks added) and the control rerun.
