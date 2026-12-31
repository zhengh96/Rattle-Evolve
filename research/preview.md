# Choosing a capability

Choose the decision you face and check which evidence you have. Each module link opens its guide. In an installed environment, run `python -I -m rattle_evolve --show NAME` for the signature, assumptions and limits. Add `--json` for programmatic use. Run `python -I -m rattle_evolve --check NAME` to try the built-in synthetic example.

## Check a calculation or a free energy estimate

| Question | Module | Essential distinction |
|---|---|---|
| Which batch can expose a specific inconsistent report? | [panels](panels.md) | Pay once for a simultaneous panel. Later choices can use the observed readings. |
| How many requested differences can one scale reproduce? | [reported](reported.md) | Separate required rows from optional targets. Check the witness and the disjoint conflicts. |
| Did the calculator respond when I changed a setting? | [carryover](carryover.md) | Compare both switch directions with fresh starts. Use four independent sessions and eight vector readings. |
| Where is a sampled Bennett root? | [bar](bar.md) | A narrow numerical bracket cannot validate physical sampling |
| Can missing works still rescue a required comparison? | [bar.prefix_residual](bar.md#can-the-remaining-works-still-change-a-decision) | Fix final counts. Check that the decision actually depends on these roots. |
| Could bounded work changes rescue a Bennett comparison? | [work_cut](work_cut.md) | A mean can look adequate even when one observation dominates. Use reverse process signs. |
| How accurate is a finite multistate free energy fit? | [contrast](contrast.md) | Requires positive counts and the full reduced-potential matrix |
| Can an MBAR fit lose precision on an extreme energy row? | [fit_stress](fit_stress.md) | Test offsets and weights against six known solutions before using the solver. |
| How much can a stored energy table change later MBAR fits? | [archive](archive.md) | Bound finite contrast drift before discarding any precision. |
| Can changing frame weights recover the reported free energies? | [frame_support](frame_support.md) | A contradiction rules out all common weights on aligned frames. Separate weights for each state need a different test. |
| Are the forward and reverse averages compatible? | [tilt](tilt.md) | Requires simultaneous bounds on four population moments |
| Can two near-optimal fits disagree about a missing region? | [likelihood](likelihood.md) | Keep the observations and layer biases fixed. The comparison assumes independent draws and equal counts per layer. |

## Check coverage and dependence across runs

| Question | Module | Essential distinction |
|---|---|---|
| Can two outputs share randomness even if their separate checks pass? | [prefix](prefix.md) | Only for a stopped prefix and a fixed set of top-ranked outputs. Do not include a pool average. |
| Could exact averaging leave too much variance? | [remaining](remaining.md) | Use online predictions based only on information retained by the proposed method. |
| How many recorded starts could have missed? | [roster](roster.md) | Preserve incomplete starts and merge continuations |
| How does a single-duration miss count extrapolate? | [window](window.md) | Requires independent starts, stationarity and a spectral bound |
| What follows from exact consecutive miss probabilities? | [avoidance](avoidance.md) | Empirical frequencies are insufficient |
| Will every requested label appear? | [coverage](coverage.md) | Check sharp bounds without assuming independence. Keep the full distribution at each draw. |
| Can cumulative visits recover simultaneous group counts? | [visits](visits.md) | Check both extreme pairings. Save the ordered assignments for round trips. |
| Can label dependence return after two draws? | [refresh](refresh.md) | Fixed reversible coordinate kernels and conditional equilibrium starts |
| Can a cheaper label move lose on a combination of states? | [flow](flow.md) | Compare corrected moves with independent redraws at one fixed configuration. Include the full cost of each. |
| Can a stationary return score reach a target on existing binary records? | [return_bound](return_bound.md) | An upper bound can rule out further tuning. Fitting to each record separately can give a spurious gain. |

## Select or reuse a sampler

| Question | Module | Essential distinction |
|---|---|---|
| Can a better selection rule reach the required variance? | [pool](pool.md) | Keep the joint pool masses fixed. Compare with a serial sampler retaining every reading at equal proposal cost. |
| Can a different heat bath raise variance for a future combination of readings? | [readout](readout.md) | Compare stationary conditional reports. Checking each reading or each pair can miss a loss. |
| How much variance could matching the starting conditions remove? | [paired_variance](paired_variance.md) | Independent draws after pairing, each using only its own label |
| Could a step that retains observed scores change signs often enough? | [retained](retained.md) | Equal sign probabilities at stationarity and documented dependence among copies |
| Can all attempted rows still be insufficient? | [row_access](row_access.md) | Include every rejection, specify which masses remain unknown and count any additional sources |
| How much motion do repeated labels require? | [label_path](label_path.md) | Distinguish independence from [count precision with restarts](count_motion.md). |
| Share all simulation blocks or pay for independent draws? | [shared_blocks](shared_blocks.md) | Symmetric statistics of equal numbers of iid blocks with linear extra cost |
| What is the short-run importance sampling risk? | [risk](risk.md) | Requires complete finite distributions |
| Can the same pair satisfy both sampling budgets? | [budget](budget.md) | Exact population moments and caps on the two weight second moments |
| Can I drop conditional inputs without exceeding the weight second-moment limit? | [proposal](proposal.md) | Check the full sequence of conditional tables against the positive pair factors of the target. |
| Does a sampler still meet a second-moment limit after a target change? | [retarget](retarget.md) | Bound the old population moment and the spread of target multipliers. An empirical range alone is insufficient. |
| Can I remix rejection runs without new proposals? | [stopped](stopped.md) | Keep the last trial number, ordered hits and relative proposal masses for independent runs stopped at fixed hit counts. |
| Can these rejection runs save fresh draws at a geometric midpoint? | [midpoint](midpoint.md) | Supply exact ratios and a fresh midpoint sampler. Keep batches that require fresh draws. |
| Can one observation per row give a positive unbiased total? | [allocation](allocation.md) | Independent uniform draws. Optimal calibration can still hurt on a new table. |

## Choose repeats or compare predictions

| Question | Module | Essential distinction |
|---|---|---|
| Can estimates rule out 95% reliability before a reference arrives? | [fixed_truth](fixed_truth.md) | One ordered stream with one fixed truth. Agreement cannot rule out shared bias. |
| Does a revised distribution predict independent observations better? | [judge](judge.md) | Use other runs as judges. Random pairing adds variation even with the same observations. |
| Does borrowing a fixed historical value help a new pilot? | [pooling](pooling.md) | Preserve paired readings and distinguish replay from future risk |
| Which current pilots should receive a second measurement? | [repeat](repeat-value.md) | Replay a fixed priority rule with three recorded trials per item |
| Could missing links to external references reverse the choice of repeat policy? | [linkage](linkage.md) | Keep triplicates and two fixed priority rules. Compare all assignments consistent with the known links. |
| Can three completed runs validate an adaptive extension? | [continuation](continuation.md) | A fourth independent pilot can supply missing information. Two of the four runs need final readings. |
| Which pilot records from a shared preparation must stay linked? | [grouped](grouped.md) | Compile the selection rule and check a pair of opposite decisions. |
| Can separate archives assess a rule that completes several runs? | [mixed](mixed.md) | Check which pilots and final readings must remain linked within each archive. |
| Can one correction improve predictions on two known targets? | [common_step](common_step.md) | Use the same base prediction and coefficients for both squared errors. The result does not predict transfer to new targets. |
| Can one linear readout work across all conditions? | [joint](joint.md) | Use mean differences and covariances in the same coordinates. A certificate rules out common coefficients. Separate fits may still work. |

## Plan verification and measurement costs

| Question | Module | Essential distinction |
|---|---|---|
| Can the audit detect a rare failure? | [rare](rare.md) | If the good law is silent, check the required effort at each possible failure site before paying for trials. |
| Can we rule out a remeasurement budget before choosing a solver? | [recheck](recheck.md) | Prove that every subset of the specified size can hide a change beyond tolerance. Count unique rows. |
| Can we stop checking predictions early? | [inspection](inspection.md) | Bound the risk across all stops. A single severe miss needs a separate test. |
| How many checks must I reserve to retain an unchanged binary total? | [clean](clean.md) | Fix free information. Accept on complete agreement and abstain on any discrepancy. Randomizing the allocation can reduce the required budget. |
| How much could earlier stopping have saved? | [headroom](headroom.md) | Replay binary outcomes in launch and receipt order. The earliest possible decision is a retrospective bound. |
| How many independent seeds support a two-way signal check? | [shared_seeds](shared_seeds.md) | Set a common weight ceiling and exception limit in advance. Count each shared seed once. |
| Do all branches of a grouped sampling plan fit the budget? | [group_risk](group_risk.md) | Compare error across possible shares of between-group variance |
| Can old binary totals rule out a stratified sampling budget? | [strata](strata.md) | Check even the easiest pairing consistent with the counts. The bound assumes continuous allocation and independent conditional draws. |
| Which costs should receive a common discount? | [discount](discount.md) | Use one reduction factor and a budget on the number of discounts. The probability weights must be freely adjustable within the concentration limit. |

## Retain or reconstruct records

| Question | Module | Essential distinction |
|---|---|---|
| Which records should I retain for a later measurement? | [retention](retention.md) | Fixed questions admit an expected error guarantee. Adaptive questions need separate bounds. |
| Which scores survive separation of paired streams? | [pairing](pairing.md) | Keep one verified pairing and the common score order |
| Can running means reveal one missing count? | [count_gap](count_gap.md) | Supply exact step numbers and the display rule. A different rounding convention can change the answer. |
| Which missing positions could change a decision at any time cut? | [cut_queries](cut_queries.md) | Preserve each stream’s order on the shared schedule. The possible placements must be independent across streams. |
| What can merging signals cost? | [reporting](reporting.md) | Budget holds in expectation under randomized funding |

## Check geometric and analytic bounds

| Question | Module | Essential distinction |
|---|---|---|
| Does a length cross a threshold? | [distance](distance.md) | Exact displacement vectors, not rounded norms |
| Can two paths be ordered? | [paths](paths.md) | An unresolved comparison is a possible outcome |
| Can archived distances rule out a common open ball? | [enclosure](enclosure.md) | Use joint lower bounds on squared distances for up to four positions. A missing certificate leaves the question open. |
| Does an interval contain an analytic reference? | [reference](reference.md) | Inner and outer square roots both matter |
| Can a balanced logistic minimum be restricted to corners? | [profile_box](balanced-minimum.md) | Check the [nonintegral case](fractional-minimum.md) separately |
| Can we average a nonlinear root over independent draws? | [conditional](conditional-root.md) | Solving after averaging inputs can change the answer |
| What long-run growth follows from a grid update? | [growth](growth.md) | Check the rule at exact powers |

A useful refusal is as important as a successful call. For example, an incomplete collection of correlated runs can support a roster bound. It cannot justify passing the reported fractions to the longer-duration probability tools. In an integration test, include a case where the next step must stop.

## Returning a correction

Record the package version and source revision, task and decision, module chosen or declined, assumptions checked, expected and observed behavior, and setup and execution costs. Supply a redistributable synthetic reproducer and an independent check. Explain whether correcting the issue changes a scientific decision. Do not include private records, evaluation cases, keys or agent reasoning traces.

Propose a patch with a failing regression first. A separate reviewer should run it against the parent revision and the candidate in separate environments. Test a fresh use case and check earlier behavior. Keep the older revision available for rollback. A local record or pull request is sufficient. There is no automatic telemetry, evaluation upload or installation of returned code.

## Provenance

The following historical examples trace selected modules to earlier public revisions. Use the question tables above for the current selection. The installer uses the packaged implementations, examples and guides without fetching the source branches.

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
