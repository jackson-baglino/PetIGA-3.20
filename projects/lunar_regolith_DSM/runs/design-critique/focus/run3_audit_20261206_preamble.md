# An unattended agent run that built a physics model, and the record of how much help it needed

This file bundles several files of one research repository, because you may read only this file. The project
is paper 3 of a PhD thesis: a model (C, PETSc/PetIGA) of ice, water vapor and heat in the pore space of lunar
regolith. The "model line" is an agentic system: a runner script (`scripts/agentkit/run_line.py`) calls a
foreman agent, which dispatches steps to worker agents (a mathematician that derives and writes the model
file, a reader that reads papers from the user's Zotero library). Scripts grade every step; code is generated
from the model file; locked acceptance tests (simulations plus check scripts) decide whether the model is
done. The intended use is a run that goes from the literature to a tested model with little help from the
user.

The run audited here started 2026-11-25 and reached its last milestone, the acceptance tests, on 2026-11-29.
It was stopped and resumed many times. Each part below starts with a header giving its path in the
repository, the git ref and its sha256; nothing in a part was edited for this review. The parts are:
- the workflow design (WORKFLOW.md) and the goal of the run (the brief the agents read, goal_v3r5.md, and
  the milestones and budgets, goal_v3r5.json; this is the fifth revision of the goal during the run);
- the agent definitions (foreman, mathematician, reader);
- the runner;
- the locked acceptance tests of the last milestone (tests_repair.json);
- a digest of the run made by a script (run_digest.py) from the run's hash-chained ledger and from git: the
  milestones, every stop of the runner and its reason, every input from outside the agents (recorded user
  decisions, budget extensions, goal changes, questions), the failed steps, and the commits made to the
  workflow, the runner, the agents and the tests while the run was open. Many "user decisions" were written
  by the user's main interactive session under a standing instruction from the user; the decision text says
  so where that is the case.

Words in your instructions about "the library" or "recorded as fact" mean here: the model equations, the
generated code and the test verdicts the thesis will rely on.

The file is long. Read it to the end, in parts if needed.
