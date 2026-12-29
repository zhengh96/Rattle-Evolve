---
name: check-reported-pairs
description: Check whether a single scale can reproduce selected pair differences across runs, assays or instruments. Use for transferring relative measurements, checking shared references or diagnosing why two calibration verdicts disagree.
---

# Check the requested comparisons

Write down the intended decision before converting the measurements. Name what shares a correction, such as a run, a laboratory or a study. A different correction on each run can fit data that one correction per laboratory cannot. Preserve the original run IDs even if a summary looks sufficient.

1. For each required report retain its ID, left item, right item, units, sign and inclusive bounds. Treat repeated reports as separate constraints. A report of an item against itself requires its interval to contain zero. Investigate multiple readings for one item in one run before constructing any additional differences.
2. If the task only asks about selected pairs, carry those edges forward. Two edges against the same reference, each allowed error h, imply at most 2h error on their difference. Adding a third edge at h changes the task. Complete the comparisons only if that is the intended requirement.
3. Use exact integer units. Keep measurement error, display rounding and decision tolerance distinct. For each report choose an inner interval contained in every possible interval for that report. One assignment satisfying all inner intervals then works in every case. If any intersection is empty, skip this sufficient check. For the opposite conclusion, choose outer intervals containing every possible interval for each report. If even this relaxation has no solution, every case is incompatible. Otherwise keep uncertainty visible. Never decide from an arbitrary narrowing.
4. Run `python -m rattle_evolve --check reported` in an environment with the package installed. Call `rattle_evolve.reported.solve(rows)` with a list of `(report_id, left, right, lower, upper)` tuples. Each means `lower <= value[left] - value[right] <= upper`. The three IDs are nonempty strings. Keep unit and sign provenance in a separate record. Independently reconstruct the rows from the source and check with `rattle_evolve.reported.verify(rows, answer)`.
5. For a conflict, trace each signed ID to its source. Check whether one extra comparison, changed sign or overwritten replicate caused it. For a fit, retain the assignment, counts of missing records and scope of the conclusion. Neither outcome identifies a faulty measurement or establishes physical accuracy.

If the requested comparisons change, solve the revised set again. A previously valid assignment might fail a new report even when another assignment satisfies both sets.

For a maximum count, first state which rows must always hold. Put the other rows in a separate list with one ID per equally weighted target. Use `reported.pack_conflicts(required, targets)` and check the returned proof with `reported.verify_packing(required, targets, proof)`. Record both endpoints. A feasible table earns the lower count. Each walk forces a distinct missed target only if the walks share no target ID. The same required row can recur. To improve the upper bound, try short conflicting subsets as seeds and keep longer conflicts that the remaining targets expose. Return the walks with the witness and the original row definitions. Never certify optimality from a gap, merge disconnected allowed intervals for a feasibility claim, or treat an answer-aware fit as a forecast.

If the experiment shares additional unknowns beyond a common item scale, use a joint model that retains those constraints. For example, with fixed predictions and one offset per laboratory, intersect the allowable offset intervals within each laboratory. Keep a small synthetic example when a change of scope alters the decision. Return a versioned correction only with evidence of what the recipient should do differently.
