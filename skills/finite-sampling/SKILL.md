---
name: finite-sampling
description: Audit small importance samples or bound the probability of missing an event on every observation of a stationary reversible chain.
---

Use the reviewed package and record the version, question, assumptions, inputs and decision threshold.

* Known finite target and proposal masses, independent sampling with replacement, expected absolute relative normalizer error — use rattle_evolve.risk.enclose. Supply integer masses in identical state order. Report an unresolved comparison when intervals overlap.
* Exact probabilities for consecutive misses and a justified spectral cap — use rattle_evolve.avoidance.bounds. Entry j counts misses on every one of the first j observations, beginning at j=1. Verify equilibrium start, reversibility and nonnegative spectrum off constants. Use fractions.Fraction. State how the cap was justified independently of the readout.
* Empirical frequencies, uncertain cap or nonstationary starts — do not feed these directly into the exact model. A probability written as a fraction can still be an estimate. Report what additional evidence is required.

For independent checking, enumerate a tiny synthetic sample or propagate only the mass that survives on miss states. Return improvements with a failing synthetic case, repaired behavior and scope. Reinstall the previous pinned revision for rollback.
