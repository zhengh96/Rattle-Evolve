# How much of a historical prediction must we recheck?

Suppose a predecessor hands you a complete prediction. You can inspect any row, choose the next one from the results, and stop whenever you like. Can you guarantee accuracy within budget even when every prediction turns out to be correct?

## A synthetic example

Two instruments each contribute 20 readings. Estimate the difference of their means to within 0.075. The historical table predicts zero throughout. Each current reading can independently be anywhere in [−1, 1]. Inspecting a row reveals that reading alone. Every allowed table requires at least 95% success.

Any pair within the first instrument could both read +1. The target then increases by 0.1. Any pair within the second could both read −1 for the same increase. Reverse the signs for a decrease. These alternatives justify two groups per direction, each with edit count two.

```python
from fractions import Fraction
from rattle_evolve.recheck import minimum_checks

groups = [(range(20), 2), (range(20, 40), 2)]
cost = minimum_checks(groups, groups, error=Fraction(1, 20))
assert cost == Fraction(80, 3)
assert cost > 26
```

Even on the all-zero table the expected number of distinct checks must exceed 26. The bound says nothing about whether 27 suffice. It does not require checking a particular number on every run. If calibration proves each instrument has total deviation zero, these changes become impossible and the prediction is exact without checks.

## Before applying the calculation

* Fix one reference table X, its scalar target D, an absolute tolerance e, and a set of allowed current tables including X. Count an abstention as failure. The probability limit applies separately on every table over the estimator's own randomness.
* One ID represents all the quantities a single query returns. Use nonnegative integer IDs consistently. Do not use different IDs for two fields delivered by the same measurement. A group is a pair of a reusable sequence of IDs and an integer k.
* For **every** k-subset of each up group there must be an allowed fixed table differing from X only within that subset, with target strictly above D+e. For down groups require strictly below D−e. A change exactly equal to e may leave the reference answer correct. A few examples cannot prove this premise.
* Free information, including historical records and cheaply observed proxies, must be the same on every alternative. Never choose an alternative using the estimator's random seed. Groups must be disjoint within each direction. They may overlap across directions. Pass an empty sequence if a direction has no certified groups.
* The function checks group structure and performs exact rational arithmetic. The user must establish the premises. If other evidence rules out some of the changes, recalculate with defensible groups. For one specified uniform inspection schedule and a count of remaining errors see [inspection](inspection.md).

## Derivation

Let p be the probability on X of a prediction at most D. Assign refusals consistently to either side. For a group of n rows choose a k-subset uniformly, independently of the algorithm. Couple execution on X and on the associated alternative with the same random choices. Until a changed row is inspected, both runs see the same results. If the algorithm queried c distinct rows in the group on X, the probability that the random subset avoids them is

    h(c) = choose(n−c,k) / choose(n,k).

The alternative fails whenever that miss coincides with the vulnerable side of the output. Denote that event of a vulnerable output by E, with probability q equal to p for up, or 1−p for down. Averaging the per-table failure bound a gives E[1_E h(C)] ≤ a. No assumption about uniform queries is needed.

The successive drops h(j)−h(j+1) = h(j) k/(n−j) decrease until the curve reaches zero. By convexity of the linear interpolation, a lower bound on E[1_E C] is the least q times c with q h(c) ≤ a. Use zero at q=0. On the segment starting at j, the corresponding line is

    q [j + (n−j)/k] − a (n−j)/(k h(j)).

For positive a the slope jumps by n/k at q=a and by (k−1)/k at each later knot q=a/h(j) below one. At zero risk use q(n−k+1). Summing within each direction counts distinct rows. Summing across directions is valid because the two output events are disjoint. The result is convex in p. The implementation sweeps the slope changes to find its exact minimum on [0,1]. This lower bound need not be attainable.

[Randomized certificate complexity](https://arxiv.org/abs/quant-ph/0210020) motivates fixing a reference and testing indistinguishable alternatives. The real-valued tolerance, signed alternatives and exact calculation here have different assumptions from Boolean verification. No novelty claim is needed to apply the check.

## Independent check and feedback

For the example, symmetry gives a minimum at p=1/2. With one group the miss probability must be at most 1/10 on that side. At 13 checks it is 21/190 and at 14 it is 15/190. Linear interpolation gives 13⅓ per group. The [tests](../tests/test_recheck.py) also invert the miss curves directly on asymmetric cases.

Report the version, evidence for the allowed changes, query unit, tolerance and risk, prior budget, bound and any resulting decision. Include a small shareable counterexample if you find a limitation. Do not send private inputs. Returning to a previous installation removes the check without altering any predictions.
