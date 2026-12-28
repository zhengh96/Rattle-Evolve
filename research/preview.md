# Choosing a capability

Start from the question and the type of evidence you already have. Run `python -I -m rattle_evolve --show NAME` for a specific module. Run the same command with `--json` to read it from a program. A missing prerequisite is a valid reason to decline a calculation.

| Question | Module | Essential distinction |
|---|---|---|
| Can one observation per row give a positive unbiased total? | [allocation](allocation.md) | Independent uniform draws. Optimal calibration can still hurt on a new table. |
| Can the audit detect a rare failure? | [rare](rare.md) | If the good law is silent, check the required effort at each possible failure site before paying for trials. |
| Can a stationary return score reach a target on existing binary records? | [return_bound](return_bound.md) | An upper bound can rule out further tuning. Fitting to each record separately can give a spurious gain. |
| Can separate archives assess a rule that completes several runs? | [mixed](mixed.md) | Check which pilots and final readings must remain linked within each archive. |
| Which pilot records from a shared preparation must stay linked? | [grouped](grouped.md) | Compile the selection rule and check a pair of opposite decisions. |
| Can cumulative visits recover simultaneous group counts? | [visits](visits.md) | Check both extreme pairings. Save the ordered assignments for round trips. |
| Can three completed runs validate an adaptive extension? | [continuation](continuation.md) | A fourth independent pilot can supply missing information. Two of the four runs need final readings. |
| How much can a stored energy table change later MBAR fits? | [archive](archive.md) | Bound finite contrast drift before discarding any precision. |
| Can we rule out a remeasurement budget before choosing a solver? | [recheck](recheck.md) | Prove that every subset of the specified size can hide a change beyond tolerance. Count unique rows. |
| Does a revised distribution predict independent observations better? | [judge](judge.md) | Use other runs as judges. Random pairing adds variation even with the same observations. |
| Can we stop checking predictions early? | [inspection](inspection.md) | Bound the risk across all stops. A single severe miss needs a separate test. |
| How many checks must I reserve to retain an unchanged binary total? | [clean](clean.md) | Fix free information. Accept on complete agreement and abstain on any discrepancy. Randomizing the allocation can reduce the required budget. |
| Does a length cross a threshold? | [distance](distance.md) | Exact displacement vectors, not rounded norms |
| Does an interval contain an analytic reference? | [reference](reference.md) | Inner and outer square roots both matter |
| Can two paths be ordered? | [paths](paths.md) | An unresolved comparison is a possible outcome |
| Do all branches of a grouped sampling plan fit the budget? | [group_risk](group_risk.md) | Compare error across possible shares of between-group variance |
| Which records should I retain for a later measurement? | [retention](retention.md) | Fixed questions admit an expected error guarantee. Adaptive questions need separate bounds. |
| What long-run growth follows from a grid update? | [growth](growth.md) | Check the rule at exact powers |
| Where is a sampled Bennett root? | [bar](bar.md) | A narrow numerical bracket cannot validate physical sampling |
| Are the forward and reverse averages compatible? | [tilt](tilt.md) | Requires simultaneous bounds on four population moments |
| Can the same pair satisfy both sampling budgets? | [budget](budget.md) | Exact population moments and caps on the two weight second moments |
| What is the short-run importance sampling risk? | [risk](risk.md) | Requires complete finite distributions |
| How many recorded starts could have missed? | [roster](roster.md) | Preserve incomplete starts and merge continuations |
| How does a single-duration miss count extrapolate? | [window](window.md) | Requires independent starts, stationarity and a spectral bound |
| What follows from exact consecutive miss probabilities? | [avoidance](avoidance.md) | Empirical frequencies are insufficient |
| Can label dependence return after two draws? | [refresh](refresh.md) | Fixed reversible coordinate kernels and conditional equilibrium starts |
| What can merging signals cost? | [reporting](reporting.md) | Budget holds in expectation under randomized funding |
| Which scores survive separation of paired streams? | [pairing](pairing.md) | Keep one verified pairing and the common score order |
| Can a balanced logistic minimum be restricted to corners? | [profile_box](balanced-minimum.md) | Check the [nonintegral case](fractional-minimum.md) separately |
| Can we average a nonlinear root over independent draws? | [conditional](conditional-root.md) | Solving after averaging inputs can change the answer |
| Which current pilots should receive a second measurement? | [repeat](repeat-value.md) | Replay a fixed priority rule with three recorded trials per item |
| How accurate is a finite multistate free energy fit? | [contrast](contrast.md) | Requires positive counts and the full reduced-potential matrix |
| Does borrowing a fixed historical value help a new pilot? | [pooling](pooling.md) | Preserve paired readings and distinguish replay from future risk |

A useful refusal is as important as a successful call. For example, an incomplete collection of correlated runs can support a roster bound. It cannot justify passing the reported fractions to the longer-duration probability tools. In an integration test, include a case where the next step must stop.

## Returning a correction

Record the package version and source revision, task and decision, module chosen or declined, assumptions checked, expected and observed behavior, and setup and execution costs. Supply a redistributable synthetic reproducer and an independent check. Explain whether correcting the issue changes a scientific decision. Do not include private records, evaluation cases, keys or agent reasoning traces.

Propose a patch with a failing regression first. A separate reviewer should run it against the parent revision and the candidate in separate environments. Test a fresh use case and check earlier behavior. Keep the older revision available for rollback. A local record or pull request is sufficient. There is no automatic telemetry, evaluation upload or installation of returned code.

## Provenance

The preview combines the public revisions listed below. The installer uses the packaged implementations, examples and guides without fetching the source branches.

| Source | Content |
|---|---|
| [f9ad609](https://github.com/zhengh96/Rattle-Evolve/commit/f9ad609608e46da44d066dbe6a77bf2320b85856) | Disjoint assessment of distribution revisions |
| [b3388ea](https://github.com/zhengh96/Rattle-Evolve/commit/b3388ea491d81ff59c2344bdfc96afe2e0b914a9) | Geometry, including reference checks from the earlier candidate |
| [743e749](https://github.com/zhengh96/Rattle-Evolve/commit/743e749d6487d27c630c142a88d57f13c7ca32b3) | Grid growth |
| [720f7df](https://github.com/zhengh96/Rattle-Evolve/commit/720f7df4fc6a40d90f68bb29320d35a46433c733) | Bennett root |
| [c6a1b0d](https://github.com/zhengh96/Rattle-Evolve/commit/c6a1b0d41acb840729348b6f9a9325f02d4ce348) | Finite runs and observation reporting |
| [80839b8](https://github.com/zhengh96/Rattle-Evolve/commit/80839b835f540464a124c3c1ca92ab360be5486b) | Pairing |
| [82e1a39](https://github.com/zhengh96/Rattle-Evolve/commit/82e1a39a69f25d780a8b7a9d4f23efc5b02d90e0) | Integer and fractional minima |
| [57d6ae2](https://github.com/zhengh96/Rattle-Evolve/commit/57d6ae2f9f04cff7182d3fdb11f4112626d2d25b) | Conditional roots, including the unchanged minimum routines |
| [167ab5b](https://github.com/zhengh96/Rattle-Evolve/commit/167ab5ba10893c57aa068aed08c4dfb887d759b6) | Repeat purchasing |
| [ca4327c](https://github.com/zhengh96/Rattle-Evolve/commit/ca4327cbfa5f78f5f0b96104fe157aa9001e9ebb) | Multistate contrasts |
| [dcd96cb](https://github.com/zhengh96/Rattle-Evolve/commit/dcd96cb492a9a7e78b98ed4cde73c1c563e8d240) | Historical pooling |
| [e9afdb3](https://github.com/zhengh96/Rattle-Evolve/commit/e9afdb3aa5ed9a347cf32a0d88930a6fd79584a2) | Grouped sampling risk |
| [fb26091](https://github.com/zhengh96/Rattle-Evolve/commit/fb2609168a4643c5cc1446b447006aadc4c1e4b3) and [55bcba0](https://github.com/zhengh96/Rattle-Evolve/commit/55bcba093e3730c8c2127c48288d1d23a56531ff) | Binary Gibbs lag and subsequence tests |

Use a separate virtual environment for each revision and return to the previous environment to undo a trial. Success on the included examples does not establish better research outcomes across agents or base models.
