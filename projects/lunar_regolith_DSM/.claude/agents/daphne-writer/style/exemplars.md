# Exemplars of the user's voice

Verbatim paragraphs from the user's own documents, chosen for how they are written, not for what they say.
Match the voice: the claim first, specifics (what, how much, compared with what), the reason, short
plain sentences, "we", and terms glossed in passing. Placeholders such as {{run_hours}} were numbers filled in by
script; in LaTeX they are `\Fact{run_hours}`.

## 1. Problem and goal (Lab Report 4, section A1, 2026-11-29)

Source: `ME295/Lab_Reports/LabReport4/report.md`, "A1. Problem and goal".

> We simulate how water ice sublimates, diffuses as vapor and redeposits in the pores of lunar regolith. Our
> current phase-field model forms a spurious gas film wherever ice touches a grain. The goal is an agent system
> that, given only the physics, the material properties and my Zotero library, reads the literature, chooses a
> modeling approach, derives the model, writes it in a machine-readable form and generates solver code. A
> separate set of physics tests then decides whether the new model is right.

What to take from it: one sentence each for the physical process, the defect, the goal and the test of success.

## 2. A failure, stated with its cause and its fix (Lab Report 4, section C2)

Source: same file, "C2. Where it broke".

> *Energy drift.* The model's own energy drifted by {{energy_drift_default}} % of the latent heat in a closed
> box. The cause was the solver, not the model: the Newton test accepted every step after one iteration. With
> per-field tolerances the drift is {{energy_drift_fixed}} of the latent heat.

What to take from it: the observation with its number, then the cause, then the evidence that the cause is the
cause.

## 3. A lesson, without hedging or hype (Lab Report 4, end of C2)

> The lesson: a run that ends with "code built, Jacobian passed" has not produced a correct model. The physics
> tests must be part of the run, and I must lock their tolerances.

What to take from it: a general rule drawn from a specific event, in two sentences.

## 4. Plain-language opening with an everyday analogy (Enceladus manuscript, plain-language summary)

Source: `enceladus_DSM/Literature/manuscript/k_eff-ice-sintering-paper/manuscript_draft_v2.tex`, line 219
(a draft the user marked "needs to be updated").

> This is why untouched snow will slowly compact and harden, why frost will grow on ice cream left in the
> freezer, and why depth hoar forms in snowpacks creating unsafe avalanche conditions.

What to take from it: an everyday example makes the process concrete for a reader outside the field. Use one
at most, in an introduction. Do not take the draft's words "accurately", "strong agreement" or "plays a central
role" from the same passage; the style lint bans them without a number.
