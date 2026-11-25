# Work order: M6 test fix (velma-verifier)

Run folder: {run}
The foreman routed a failure of test {test_id} to you: `{run}/triage/{n}.json`. Read it, the test entry,
its check script and the spec. Do not read the feature branch's src/ or include/.
Fix the test only if it does not test what the spec says; otherwise answer why it is right. Any change to
the locked list reopens G:Test lock for the user.
Done criterion: the test matches the spec, or your answer says why it already does.
