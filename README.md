# Rattle-Evolve

Can a new researcher, working with a different model or agent system, use a predecessor's work to reach a more reliable result or spend less overall? We study when to adopt, combine, revise or decline a method. We count the work of creating, verifying and maintaining it alongside the cost of use.

## Start with a decision

Browse the [question index](research/preview.md) or [install from a reviewed checkout](#install-and-check). Look for a maintained scientific library or community skill first. Use these tools when their assumptions match a question your current workflow leaves open.

Before carrying an acceptance or stopping rule into a new workflow, [check which examples distinguish the rule from plausible shortcuts](skills/check-decision-transfer/SKILL.md). The standalone skill includes a Python helper. No package install or external service is required.

If evaluation cases reuse observations, [compare equally large panels with no source overlap within each panel](skills/check-source-overlap/SKILL.md) before recommending a method.

| What do you have? | What decision can it inform? | What could still go wrong? |
|---|---|---|
| A label distribution at each draw | [Bound the chance of seeing every required label](research/coverage.md) | A probability conditional on the path so far may not be the marginal at that draw. |
| Two outputs using the same initial random draws | [Bound dependence after ranking candidates](research/prefix.md) | Returning the full pool or letting the context change scores invalidates the bound. |
| Two finite heat baths reporting conditional means | [Check a whole family of future readings](research/readout.md) | Every single component and every pairwise difference can improve while a weighted contrast gets worse. |
| A proposal to integrate out expensive variables | [Test how much variation would remain](research/remaining.md) | Each prediction may use only retained inputs and past records. |
| A proposed change to a fixed set of work values | [Rule out joint Bennett acceptance and Kish targets](research/work_cut.md) | You need a bound on each change, including any correction for a change of variables. |
| A multistate free energy solver | [Check for lost contrasts using synthetic tables](research/fit_stress.md) | A small residual after rounding can describe a different table. |
| Every attempted sample, including rejections | [Check a necessary budget for estimating a log ratio contrast](research/row_access.md) | The two alternatives must be possible even after accounting for prior knowledge. |
| Repeated labels and a partially retained environment | [Bound how often an event must change](research/label_path.md) or [check a count variance target](research/count_motion.md) | Precise counts can coexist with correlated labels. Momentum reversal alone is insufficient for the variance calculation. |
| Differences reported for selected pairs | [Check a common scale or bound how many targets it can meet](research/reported.md) | [Changing which pairs count](skills/check-reported-pairs/SKILL.md) can reverse a verdict. |
| Difference reports and prices for batches of readings | [Choose the next panel](research/panels.md) | The cheapest way to identify one error may depend on the first batch of results. |
| A calculator and two settings | [Probe whether call order affects the result](research/carryover.md) | An unchanged response can have a physical explanation. |
| Runs with restarts | [Bound the fraction of original starts with no hit in a fixed window](research/roster.md) | An independent start need not be equilibrated. |
| State energies on fixed frames and reported free energies | [Try to rule out all common frame weights](research/frame_support.md) | An inconclusive result does not establish compatibility. |

After installation, an agent can inspect the catalog, check one method against its own input requirements and try its synthetic example.

```sh
.venv/bin/python -I -m rattle_evolve --json
.venv/bin/python -I -m rattle_evolve --show carryover --json
.venv/bin/python -I -m rattle_evolve --check carryover
```

The [skills](skills/) guide method selection. The [Python package](rattle_evolve/) performs the calculations. Before using an output to change a decision, check it independently. [Report a correction, a failed transfer or a useful outcome](research/transfer.md) with a reproducible example that you can share.

**Does your solver accept Python fractions?** [Replay an existing unittest file](research/fraction_replay.md) to check whether caller-supplied integer components reach multiplication. This offline developer tool reports the source lines to inspect and distinguishes missing coverage from a completed check.

## Open research questions

| Priority | Question | Public evidence | Next decision |
|---|---|---|---|
| Primary | [When should a new agent reject, reuse or revise a method?](https://github.com/zhengh96/Rattle-Evolve/issues/28) | [Independent evaluation](research/judge.md) and [verification cost](research/recheck.md) | Does keeping alternatives help a new recipient choose before seeing the outcome? |
| Application | [Which past measurements need to stay linked?](https://github.com/zhengh96/Rattle-Evolve/issues/29) | [Shared starts](research/grouped.md) and [separate archives](research/mixed.md) | Can a recipient avoid a repeat at the same accuracy after counting verification and storage? |

Both questions remain open. The examples establish what can be checked under stated assumptions. Follow the [comparison and return procedure](research/transfer.md) to test a new use, report a failed transfer or contribute a correction.

## Can I trust a calculation after changing settings?

**New in 0.3.0rc39.** [Test for carryover](research/carryover.md) with a fixed input, two settings and eight readings. Check both directions against fresh starts before relying on an apparent lack of response. Run `python -m rattle_evolve --check carryover` for a synthetic example.

## Should I reuse a sampling plan?

**Is it worth tuning how I pick a candidate?** [Find the best reversible selection rule](research/pool.md) for fixed finite pools and an occupancy indicator. Check the optimality certificate separately. Compare against a serial sampler that keeps every reading when those readings are free.

**Can I save runs by pairing starting conditions?** [Find the best label pairing](research/paired_variance.md) before drawing the outcomes. The variance that remains within each group sets a floor on what matching alone can achieve.

**Is it cheaper to reuse the same draws for two estimates?** [Check which sharing policy the saved moments justify](research/shared_blocks.md). Two studies can agree on the entire joint distribution under full sharing and still need different policies.

**Still waiting for a reference?** [Check a 95% accuracy claim](research/fixed_truth.md) from up to 32 ordered attempts at the same scalar target. This can rule out a reliability claim early. Agreement alone cannot establish accuracy.

**Can we report only batches that cost nothing extra?** The [default midpoint policy](research/midpoint.md#does-the-default-policy-also-bias-batches-selected-by-cost) can bias the first output even with equally sized archives. See the small-case criterion and the independent path sum in 0.3.0rc44.

**Sampling correction in 0.3.0rc42.** Fixed-width components in a Python `Fraction` could change which [midpoint draws](research/midpoint.md) were retained in rc37–rc41. Reconstruct affected runs from intact inputs and recompute the draws and dependent results.

[Can a different starting label rescue path overlap?](research/bar.md#before-changing-the-starting-label) Screen all label choices with one randomized or paired pilot. Use the raw works before any selection correction. A small ceiling suggests changing the switching protocol if the goal requires overlapping paths.

[Can missing endpoint labels change a work-based decision?](research/bar.md#when-a-path-must-end-in-a-specified-region) Use `bar.return_residuals` when you know how many paths reached each target but some links to individual works have been lost. Check both extreme assignments before recovering more labels.

**New in 0.3.0rc38.** [Can excellent fits disagree about a missing region?](research/likelihood.md) Compare two models on the same observations before spending more on fitting. A synthetic example puts them within 0.0002 natural log units of the optimum, yet one crosses the decision threshold and the other does not. Try `python -m rattle_evolve --check likelihood`.

**New in 0.3.0rc37.** [Can earlier rejection runs reduce the number of fresh draws at a geometric midpoint?](research/midpoint.md) Keep the stopping counts. Use the supplied reference sampler to buy just the missing draws. Filtering for batches with no purchases can bias the result. Try `python -m rattle_evolve --check midpoint`.

**New in 0.3.0rc36.** [Can you remix independent rejection runs without new proposals?](research/stopped.md) Keep each source's final trial number with its fixed success count, ordered marks and envelope mass. Learn the sharp limit on how many draws this supports and why querying a fixed archive twice does not double the evidence. Try `python -m rattle_evolve --check stopped`.

**New in 0.3.0rc35.** [Can missing links reverse a repeat decision?](research/linkage.md) Compare two ways of buying repeat measurements against external references. One confirmed link can settle the choice even if both policies always report the same value for that row. Try `python -m rattle_evolve --check linkage`.

**New in 0.3.0rc34.** [Which gaps in a record matter for this decision?](research/cut_queries.md) When timestamps are missing, find the smallest fixed set of rank comparisons needed to decide if a threshold was crossed at any time cut. The example uses two ordered streams and a fully specified event table.

**New in 0.3.0rc33.** [Can changing frame weights recover a reported free-energy vector?](research/frame_support.md) Before trying more subsampling rules, check if the recorded states jointly exclude every shared set of weights. A contradiction can survive arbitrary changes of the common reference on each frame.

**New in 0.3.0rc32.** [Can a finite model settle a rare-state question directly?](examples/conditional_odds/README.md) Bound the odds of one state against all alternatives in a pairwise model. Start with cheap local bounds, then refine selected conditional probabilities. Includes a C++17 kernel, a Python driver and an exhaustive check for small examples.

[Can a position move change sign after the next integration step?](examples/periodic_response/README.md) Use a synthetic periodic pair to check the momentum phase, rejected moves and the timing of an observable. Includes an optional interval calculation.

[How much can an incomplete audit prove?](examples/completion/README.md) Check a fixed prediction before paying for all the new measurements. Get a pair of completions that explain an undecided result, and see why a bounded response alone can fail to resolve it.

[Can a few new measurements improve a historical correction?](examples/split_audit/README.md) Estimate the mean from a uniform sample, then use a complete validation table to compare budgets. A predictor trained on two measurements can help at one budget and hurt at another.

[Did the pilot help choose which work to continue?](examples/matching/README.md) Compare the actual plan to borrowing one from a run separate from both the prediction and its reference. A random shuffle can reverse the conclusion.

[Can a previous run supply one new draw?](examples/reuse/README.md) Compare a certified rejection bound with a sampler that uses exact likelihood ratios. Both require a random bank of independent starts. A fixed collection seen during design needs a different analysis.

[Can shorter runs improve on full measurements?](examples/prefix_value/README.md) Check the linear prediction needed to justify each price across an interval of target ratios. A joint archive can rule out every listed group even when each group is cheap.

[Check whether a reference correction can reverse a ranking](examples/reference_check/README.md). Compare two fixed sets of predictions against shared reference intervals. Retain the smallest subset of already verified references that establishes a strict winner under these assumptions.

[Check whether the next work pair can change a screening decision](examples/paired_stop/README.md). For equal-count Bennett pilots that must also survive every paired deletion, a rational witness can rule out all completions. It cannot certify physical accuracy.

[Check whether occasional unrestricted moves could be enough](examples/move_quota/README.md) using two event probabilities. The example budgets both directions together and returns an exact rational interval for the best possible overlap under one local restriction.

[Check the effect of one or two bad predictions](examples/pair_risk/README.md) before ordering new measurements. Even a plan that gives every item the same chance can triple the error variance. The check returns a safe mixing probability and a counterexample at the next grid point.

## Can two panels share measurements?

[Price a shared launch schedule](examples/shared_launches/README.md) for an action required whenever every score reaches a fixed target. The exact minimum can depend on whether the error limit applies before drawing a schedule or separately to every schedule. The example uses independent synthetic observations and the Python standard library.

## Check a sampler before discarding its target

An accurate sampler for one task can leave a later measurement undetermined. [Construct two targets with the same sampling summary](examples/moment_witness/README.md) and compare their predictions using exact fractions. Run `python examples/moment_witness/witness.py` from a checkout.

## Try the OpenMM example

When several states share a control value, [reuse their energies while keeping the native active force](examples/openmm_panel/README.md). The optional example includes a synthetic check and explains when to fall back to full calls. It runs from a checkout and leaves the portable package dependencies unchanged.

## Try the portable preview

**New in 0.3.0rc31.** [Fit a positive unbiased total from one measurement per row](research/allocation.md). Learn how one row's selected index can change the weight of another row. Run `python -m rattle_evolve --check allocation` to see both exact calibration and an adverse transfer. Each row must be drawn independently and uniformly.

**New in 0.3.0rc30.** [Can a cheaper label move lose on a combination of states?](research/flow.md) Run `python -m rattle_evolve --check flow`. With exact finite inputs, `rattle_evolve.flow.witness` can identify a slow combination even when every individual state looks efficient.

**New in 0.3.0rc29.** [Can one correction improve predictions on two targets?](research/common_step.md) Run `python -m rattle_evolve --check common_step` for synthetic examples. Use `rattle_evolve.common_step.decide` on your own vectors to find an improving combination or rule out every allowed step before tuning weights.

**New in 0.3.0rc28.** [Can old totals rule out a stratified sampling budget?](research/strata.md) Use unlinked counts to check whether even the easiest binary pairing would be too expensive. Run `python -m rattle_evolve --check strata` or `--show strata`.

**New in 0.3.0rc27.** [Can an old sampler meet a second-moment limit after the target changes?](research/retarget.md) Check a guarantee using the old population moment and the spread of the target correction. Run `python -m rattle_evolve --check retarget` or `--show retarget`.

**New in 0.3.0rc26.** [Which costs should get the same proportional reduction?](research/discount.md) Return a feasible subset and exact weights, or exclude every subset by scanning consecutive ranks under a concentration constraint. Run `python -m rattle_evolve --check discount` or `--show discount`.

**New in 0.3.0rc25.** [Can one linear readout work across all conditions?](research/joint.md) Keep the cross products of paired measurements and check whether a proposed certificate rules out every shared set of coefficients. Run `python -m rattle_evolve --check joint` or `--show joint`.

**New in 0.3.0rc24.** [Could an earlier decision have saved enough work?](research/headroom.md) Replay an experiment with out-of-order results. Compare a fixed rule with the earliest decision any allowed rule could have made on the same log. Use this limit to decide whether another round of optimization is worth its cost. Run `python -m rattle_evolve --check headroom` or `--show headroom`.

**New in 0.3.0rc23.** [How many independent seeds do I need before ruling out a two-way signal?](research/shared_seeds.md) Compare separate and shared measurements under a fixed cap on fresh seeds. Run `python -m rattle_evolve --check shared_seeds` and `--show shared_seeds` for the decision rule, proof and limits.

**New in 0.3.0rc22.** [How much must I check before accepting a binary total?](research/clean.md) Find the minimum budget for an audit that accepts a matching table and can abstain after a discrepancy. Run `python -m rattle_evolve --check clean` for a synthetic example and `--show clean` for the proof and limits.

[Can archived pair distances rule out a common open ball?](research/enclosure.md) Check up to six squared distance bounds without retrieving the original coordinates. Run `python -m rattle_evolve --check enclosure` for a synthetic example and `--show enclosure` for the proof and limits.

**New in 0.3.0rc20.** [Can the audit detect a rare failure?](research/rare.md) If an inherited method can fail at one site and every other observation is silent, find the smallest check budget under explicit detection assumptions. Run `python -m rattle_evolve --check rare` for a two-site example and `--show rare` for the decision rule.

**New in 0.3.0rc19.** [How many conditional inputs can we drop?](research/proposal.md) A sampling shortcut can pass each local check and still fail a joint requirement. Run `python -m rattle_evolve --check proposal` to verify both the failure and a smaller change that works.

**New in 0.3.0rc18.** [Can later running means identify a missing count?](research/count_gap.md) Check the recording convention before filling a gap. In the example, rounding down forces the answer 2 even though rounding to nearest can give the same displays with a missing count of 0. Run `python -m rattle_evolve --check count_gap`.

**New in 0.3.0rc17.** [When can we stop tuning a score?](research/return_bound.md) For a sequence of binary observations after a zero, certify the best total any one eligible rule could achieve on the archive. Run `python -m rattle_evolve --check return_bound` to see why choosing a separate rule after each observation can inflate the result even for fair independent bits.

**New in 0.3.0rc16.** [Finishing several runs](research/mixed.md) can require two different kinds of evidence. Check whether separate archives already contain both. The guide includes a pair of populations where observing every pilot and even all complete pairs still gives opposite decisions.

**New in 0.3.0rc15.** [Pilots from one preparation](research/grouped.md) can tell a different story from independent starts. Compute how many records must stay linked to compare a selection rule with uniform choice. Generate two populations with identical shorter records and opposite decisions, then check both directly.

**New in 0.3.0rc14.** [Simultaneous visits](research/visits.md) gives exact count ranges when only the number of visits by each carrier to each window survives. Verify both extremes with integer sums. The guide shows why even all pair counts can lose the evidence for repeated round trips.

**New in 0.3.0rc13.** [Choosing which pilot to finish](research/continuation.md) can look helpful or harmful depending on which runs serve as the reference. Compare a frozen policy with uniform choice using four independent starts. Only two need final readings. The guide shows when three complete records alone are insufficient.

**Numerical correction in 0.3.0rc11.** Earlier modules could overflow when a Python `Fraction` retained fixed-width integer components. For example, a one-dimensional length of 2³² could be reported as zero. If you used these inputs, regenerate all affected result objects from intact sources, including any saved plans or certificates. Convert both components to Python integers before creating a fraction or performing arithmetic. Install the package with its internal helpers. The package cannot recover values that overflowed before input.

## Install and check

The [Python package](research/preview.md) requires Python 3.10 or later and uses only the standard library at runtime. You can import individual functions or use the command-line catalog without a model, API key or agent host. Since 0.3.0rc43 some type aliases expand in printed signatures. Use the entry names and parameters for discovery. Separate source examples can have additional requirements.

From a reviewed checkout, run `python3.12 -B -m unittest discover -s tests`. On Python 3.10 only, source tests need `tomli>=2` to read project metadata, available via the `test` extra. The installed suite reads the wheel metadata directly. To install into a separate environment, run

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install .
.venv/bin/python -I -m rattle_evolve
.venv/bin/python -I -m rattle_evolve --check
.venv/bin/python -I -m rattle_evolve --show roster
.venv/bin/python -I -m rattle_evolve --json
.venv/bin/python -IB -m unittest discover -s .venv/share/rattle-evolve/tests
```

Use `--show NAME --json` for a single guide and `--check NAME` to verify its synthetic example. The installed distribution includes the full test suite for offline review. Run it outside the checkout in a clean environment. The tests check the implementation. Callers still need to establish the scientific assumptions. To pass a correction forward, follow the [return procedure](research/preview.md#returning-a-correction).

### Offline installation

On a build host with access to the build requirements, run the following from a reviewed checkout using an empty output directory. Record the revision and send the checksum through a trusted channel.

```sh
git rev-parse HEAD
python3.12 -m pip wheel --no-deps --wheel-dir dist .
python3.12 -m pip hash dist/*.whl
```

Copy just the wheel into an empty directory on an authorized host. Compare the hash with the build record before installation. The commands below assume a POSIX host with Python 3.10, pip and venv. Run from the directory containing the wheel.

```sh
python3.10 -m pip hash ./*.whl
# Continue only if the digest matches.
python3.10 -m venv .venv
.venv/bin/python -m pip install --no-index --no-deps ./*.whl
.venv/bin/python -I -m rattle_evolve --check --json
.venv/bin/python -IB -m unittest discover -s .venv/share/rattle-evolve/tests
```

To roll back, switch back to the previous environment. Retain the wheel, digest and relevant inputs for independent review.

## How much precision should we keep for future fits?

Use [archive](research/archive.md) to bound how much a later multistate Bennett acceptance ratio (MBAR) contrast can change when a table is rounded. Check the actual restored rows once, then reuse the bound for matched subsets and weights. Try `python -m rattle_evolve --check archive` for an exact example.

## Can an accurate historical prediction eliminate new measurements?

[Recheck](research/recheck.md) bounds the expected number of rows any adaptive estimator must inspect even when the old table is correct. A synthetic example rules out a budget of 26 checks for 40 records. Try `python -m rattle_evolve --check recheck`.

## Do new measurements improve a distribution estimate?

[Judge](research/judge.md) compares two forecasts made within each run against the other runs' observations. It also measures how much choosing a random pairing can change the score. Try `python -I -m rattle_evolve --check judge` for a case where judging a revision on its own data reverses the conclusion.

## Can I stop verifying a batch of predictions early?

[Inspection](research/inspection.md) computes the chance of leaving too many errors after replacing every checked prediction. Two stopping rules can each pass a 5% limit and fail together. Run `python -I -m rattle_evolve --check inspection` after installation to reproduce this example. If a single large error matters, first use `severe_floor` to test whether the proposed budget is even possible.

## Which records should I keep for a future measurement?

[Retention](research/retention.md) chooses a fixed number of records from an ordered archive. It gives a checkable worst-case error for questions fixed independently of the draw. If the researcher chose the question after inspecting the retained records, use the separate ranges in `Plan.bounds`. Run `python -I -m rattle_evolve --check retention` after installation.

## Can a label forget its start and remember it later?

The [refresh example](research/refresh.md) shows why a single successful lag can mislead. Its second Gibbs label is independent of the initial label for every mixture weight. Dependence returns at the third draw for some weights. Run `python -I -m rattle_evolve --check refresh` after installation. The checker accepts finite reversible flows and reports exact counterexample priors.

## Choosing a measurement question

For direct importance sampling in both directions, [budget](research/budget.md) checks if one pair of populations can meet both second-moment caps. Two separate checks can miss a conflict. The guide includes a sharp lower bound when only two population means are available.

Use [tilt](research/tilt.md) to check whether two forward and two reverse work averages could arise from the same pair of equilibrium populations. It can reject a joint explanation even when both directions separately have positive variance. Run `python -I -m rattle_evolve --check tilt` after installation. The accompanying guide explains why a pass alone cannot validate a simulation.

In the JSON catalog, `capabilities` lists primary calls. Inspect `related` when present. For example, `related.pooling` exposes the full callable path, signature, assumptions and loss direction for users who have two readings per trial.

* To compare a fixed historical weight with a single current measurement, use [pooling](research/pooling.md). Keep pairs intact. The same two columns can imply opposite decisions under a different pairing.
* To evaluate buying a second current measurement on a limited set of items, use [repeat](research/repeat-value.md). It requires recorded triples and a fixed priority policy.
* To compare fixed sampling plans with a setup charge per group, use [group_risk](research/group_risk.md). It checks every branch and bounds mean squared error when the variance split is uncertain.
* To check the numerical accuracy of a fitted multistate free energy difference on a fixed sample, use [contrast](research/contrast.md). A numerical certificate leaves the question of sample quality open.

```python
from rattle_evolve.pooling import paired_excess

assert paired_excess([(-1, -1), (1, 1)], (1, 0), (1, 1)) == 1
assert paired_excess([(-1, 1), (1, -1)], (1, 0), (1, 1)) == -11
```

Here a positive value means higher replay loss. The [full directory](research/preview.md) links each method to the version it came from and the conditions for using it.

## Example · exact distance bounds

Use integer arithmetic to enclose the sum of Euclidean lengths of rational displacement vectors. The comparison can abstain at a specified precision limit.

```python
from fractions import Fraction
from rattle_evolve.distance import refine

vectors = [(1, Fraction(1, 2**40))]
assert refine(vectors, 1, limit=32).decision == "unresolved"
assert refine(vectors, 1, limit=128).decision == "above"
```

The squared length is exactly 1 + 2⁻⁸⁰. Ordinary binary64 addition rounds that value to 1. The exact calculation certifies a strict inequality. See the [derivation and limitations](research/distance.md) and the [agent instructions](skills/distance-bounds/SKILL.md). Remove the package with `.venv/bin/python -m pip uninstall rattle-evolve`.

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
