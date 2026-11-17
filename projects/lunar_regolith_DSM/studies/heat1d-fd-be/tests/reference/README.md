# Reference outputs for heat1d-fd-be tests (DEV TOY DRY RUN)

No regression reference is stored here. The toy module `toy/heat1d.py` does not exist on main, and the work
order says there are no baseline tests on main for the toy. Every test in `../tests.json` has
`"baseline": "none"`.

The expected values the tests use are written into the test scripts, each with its source:
- spec.md scratch values: heat-1 (5.2340e-4, 1.3016e-4), heat-2 (7.5869e-4, 3.7746e-4), heat-4 (7.0172e-6),
  infra-2 (f samples from mms_sources.py), heat-10 (dtau_max = 4.27e-4);
- closed forms computed inside the scripts: S44 and S45, M4-4 (dense oracle), M4-8 and M4-9.

Plumbing run on the worktree (2026-11-16 19:34-19:36), one call per test id:

    scripts/model_development/run_test.sh --tests <worktree>/projects/lunar_regolith_DSM/studies/heat1d-fd-be/tests/tests.json \
      --id <id> --project <worktree>/projects/lunar_regolith_DSM \
      --out <repo>/projects/lunar_regolith_DSM/runs/model-development/dev-toy1/tests --draft

Result: all 18 ids ran under the caps (1 rank, wall_minutes 2 to 10). Each printed a JSON verdict and failed
with `ModuleNotFoundError: No module named 'toy'`, as expected before M6.
