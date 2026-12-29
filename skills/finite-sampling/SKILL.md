---
name: finite-sampling
description: Plan how to pair starting conditions before sampling. Audit repeated accuracy claims without a reference, small importance samples, incomplete runs, stationary miss probabilities or loss of information in a funding decision.
---

Use the reviewed package and record the version, question, assumptions, inputs and decision threshold.

Before coupling two starts to reduce the variance of a difference, check that the labels are available before launch. If the two continuations are independent and each uses only its own label, run `python -m rattle_evolve --show paired_variance`. Compare the minimum with the variance budget. Record where the conditional moments came from. If estimated, test the plan on fresh outcomes before making a savings claim. Shared noise after launch needs a different check.

For repeated estimates without a trusted answer, check whether one fixed scalar truth and one predeclared absolute tolerance apply. If each attempt is claimed to have at most a 5% chance of missing given its full past, see `python -m rattle_evolve --show fixed_truth`. Use one ordered stream of up to 32 complete attempts. Include failed attempts as `None`. A rejection challenges that reliability claim. No rejection leaves accuracy unresolved, especially when attempts share a possible bias.

If you must accept a perfectly matching binary table and can abstain on a discrepancy, run `python -m rattle_evolve --show clean`. Fix the smallest unacceptable change in the total and the allowed probability of a false acceptance. Use the randomized plan exactly. A check must reveal just one current label. If known constraints rule out some changes, the minimum can fall. For a limit on remaining individual errors after corrections, see `inspection`.

For a finite target given by positive pair factors, check a candidate sampler with `python -m rattle_evolve --show proposal`. Record the actual conditional tables in sampling order. Check the whole target after dropping inputs. If the bounds straddle the limit, increase precision or leave the decision unresolved. Record the cost of fitting the tables separately from verification and sampling.

For a scalar prediction with one measurement per row and a uniform error requirement, try `rattle_evolve.recheck.minimum_checks` before allocating a new budget. Justify the allowed changes for every subset in each group first. Compare the exact expected cost lower bound to the budget. Keep looking for a solver if the lower bound alone is inconclusive. Decline this check if a query can reveal other rows or the alternatives change free information.

When selecting what to report before a later funding decision, use rattle_evolve.reporting.audit only for distinct observable signals with known integer relative frequencies. Each signal receives one label. Check that funding costs one unit, randomization is allowed under an expected budget and conditional rewards lie in [0,1]. Return the maximum loss and synthetic witness. Keep the original observations if the bound exceeds the acceptable loss or if the subset limit was reached.

* Known finite target and proposal masses, independent sampling with replacement, expected absolute relative normalizer error — use rattle_evolve.risk.enclose. Supply integer masses in identical state order. Report an unresolved comparison when intervals overlap.
* Fixed list of starts, possibly incomplete or dependent — use rattle_evolve.roster.first_window. Verify the enrollment list and join continuations before counting each origin once. Keep empty prefixes. Report counts and the fraction range under arbitrary missing tails. Never substitute these fractions for population probabilities.
* Exact probabilities for consecutive misses and a justified spectral cap — use rattle_evolve.avoidance.bounds. Entry j counts misses on every one of the first j observations, beginning at j=1. Verify equilibrium start, reversibility and nonnegative spectrum off constants. Use fractions.Fraction. State how the cap was justified independently of the readout.
* Only one duration recorded, with a valid probability interval for complete misses — use rattle_evolve.window.from_interval. A confidence interval retains its coverage assumptions. Check the same spectral and stationarity conditions as for exact prefixes.
* Independent, identically distributed equilibrium restarts, with duration, number of starts, horizon, event and error level selected before sampling — use rattle_evolve.window.from_independent_runs. Require the same finite reversible transition kernel and cadence, nonnegative spectrum and a justified cap below one. Count runs with no occurrence at all. Report the propagated confidence interval and assumptions. Each endpoint includes at most 2^-32 absolute numerical slack.
* Overlapping windows, related starts, uncertain cap or nonstationary starts — do not feed these directly into the confidence routine. A probability written as a fraction can still be an estimate. Report what additional evidence is required.

For independent checking, enumerate a tiny synthetic sample or propagate only the mass that survives on miss states. Return improvements with a failing synthetic case, repaired behavior and scope. Reinstall the previous pinned revision for rollback.
