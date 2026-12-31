---
name: bar-root
description: Check a Bennett acceptance ratio root, a residual sign, whether remaining works can rescue a comparison, a proposed correction or a pilot bound on path overlap.
---

Use an installation with rattle_evolve.bar. Confirm forward and reverse reduced work arrays and their sign convention before use. Use integer or Fraction inputs, repeated once per sample. Expand frequency tables explicitly. Keep the recorded words and any input conversion separate.

1. Record the finite-sample question, units, width, precision and step cap. This is a numerical check only. Do not use a narrow root interval as a confidence interval. If a path must end in a specified region, use the restricted procedure below in place of steps 2 and 3.
2. Call bracket(forward, reverse, width=width, bits=bits, steps=steps). If it returns None, retain the unresolved case. For an interval, call verify on the original samples and endpoints.
3. To audit a proposed answer d, call residual(forward, reverse, d, bits=bits). A positive lower bound puts d above the root. A negative upper bound puts d below the root. The bounds apply to a scaled residual. Report the scale with them. An interval straddling zero cannot prove convergence.
4. When a check fails, minimize a synthetic reproducer. Return a patch against the installed revision, a separate mathematical or numerical check, regression tests, costs and remaining limitations. Keep private data and unreleased evaluations out of the patch.

## Before changing recorded work values

Use this route only for equal sample sizes on fixed observations. Check the signs first. For a table of B minus A gaps measured at both ends, negate the B-end column to obtain reverse process work. Include every occurrence. Record the proposed hard bound on each reduced work change and both target minima before inspecting the result.

Use rattle_evolve.work_cut.find_cut with radius, mean and kish. A zero cut is valid. Check for None explicitly. Recheck any split with work_cut.verify on the original ordered inputs. A verified split rules out reaching all three minima under these changes. If no split is found, preserve the uncertainty. Read research/work_cut.md for a failure of the relaxation. Skip this test when the proposal introduces new observations or only bounds an average.

## Before completing a fixed sample

Use bar.prefix_residual(forward, reverse, delta, final=(nf, nr)) with
the planned total counts, equal weights and immutable observations.
An upper bound below zero puts every completed root above delta. A
lower bound above zero puts every root below delta. Otherwise withhold
judgment. Never add missing counts to the scaled residual in step 3.
Only stop if these bounds contradict an actual required condition and
partial evaluation is allowed. See the linked-report example in
research/bar.md. Record the observed inputs, count plan and cut for
independent replay. Recheck the conditions when the protocol changes.

## Before spending more on label selection

For a fixed number of independent starts per direction, try bar.pilot_overlap with raw works and an explicit risk. Verify whether each forward start used a uniform random label or recorded all label works together. Keep reverse work in the reverse process sign. Read the sampling assumptions in research/bar.md. A small upper limit restricts common path mass for changes to the forward label alone. An inconclusive limit gives no reason to expect adequate sampling. Record changes to the protocol separately.

## Restricted endpoints

Confirm the initial ensembles, reverse protocol, two terminal tests and total hit counts independently. Supply every attempt as (reduced work, True/False/None) with None only for a lost link. Use the reverse process sign. Call bar.return_residuals(forward, reverse, delta, forward_hits=n, reverse_hits=m). If the first result has lower > 0, all compatible roots lie below delta. If the second has upper < 0, they all lie above. Otherwise distinguish assignment ambiguity from arithmetic uncertainty using the guide in research/bar.md. Recheck with restored links when needed. Never treat absent paths or missing work values as lost flags.

Remove the package with python -m pip uninstall rattle-evolve in the dedicated environment. No background process is installed.
