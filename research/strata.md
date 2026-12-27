# Can old totals rule out a stratified sampling budget?

An archive lists the counts at two endpoints A and B in each stratum. It also lists the total hits for a binary event at each endpoint. The link between stratum and event is lost. Before paying to reconstruct that link, check whether **even the easiest compatible pairing** costs too much.

## Try it

```python
from fractions import Fraction
from rattle_evolve.strata import bounds

cert = bounds([(4, 4), (4, 4)], hits_a=8, hits_b=2)
assert cert.lower == cert.upper == Fraction(9, 4)
assert cert.lower > 20 * Fraction(1, 10)
```

Here even 20 independent draws with a variance budget of 1/10 fail the first-order check. If another independent part of the computation needs at least five distinct paid calls, only 15 of a total 20 can be spent here. Charge each call once.

`lower` and `upper` enclose the **minimum coefficient over possible pairings**. The upper value uses the compatible per-row event counts in `hits`. It gives no upper guarantee for the missing original table. For instance, with two rows (2,2) and two hits per endpoint, matching the two hit lists allows zero, while opposite lists can give coefficient four. If the lower bound is inconclusive, retain the link or measure again. Never use a rearranged table as physical evidence.

The witness can be suboptimal. For rows (1,2), (1,3), (5,2) with five hits at A and none at B, the returned A counts (1,0,4) give a coefficient above 0.95. Counts (0,0,5) give 40/49. Use the lower bound to reject a budget, never the price of a single witness.

## Statistical model

Normalize counts by their common positive endpoint total n. In stratum i let d₁ and d₀ be the signed differences A minus B for event and complement, using joint probabilities with denominator n. For example these differences occur in the first-order error of a log ratio estimated from two stratified integrals. Draw one of the two labels with probability r and use its signed contribution divided by that probability. Assume exact contributions conditional on the label, independent draws, fixed stratum quotas and continuous allocation fractions. All proposals must cover the support. Below, zero weights are limits of positive designs.

The infimum variance of one such draw is
`(|d₁|+|d₀|)² − (d₁+d₀)²` by Cauchy–Schwarz. A second application across strata gives the square of the sum of their standard deviations as the best variance coefficient V. Divide by the number of draws. Multiply by the square of any physical scale applied to the contrast. A lower bound remains valid for a finer random label observed under this design by the triangle inequality. If the strata themselves change, the check must be redone.

## Why sorting is sufficient for the bound

Take the event or its complement so A has at least as many hits as B. Let X be A misses, Z be B hits and E = X+Z ≤ n. In a row (a,b) write t for the number of these exceptions combined. The two signed counts are a−t and t−b. Up to the factor 2/n the row standard deviation is at least

    f(t) = √[(a−t)₊(b−t)₊].

Equality holds for t ≤ max(a,b). Write m = min(a,b). On [0,m] this function is concave, with second derivative −(a−b)²/(4 f³) in the interior. For m = 0 its lower bound is zero. Otherwise the chord is √(ab) times (1−t/m), clipped at zero. Minimize the sum of chords by spending exceptions first where √(ab)/m is largest. Its square is max(a,b)/m. This exchange argument applies to the chords. At most one partly filled row can have a gap from the root.

If E fits within the sum of capacities, split the assigned exceptions into X and Z in any order. Otherwise first fill every m, using up to X misses. Extra exceptions of each kind fit on that endpoint's larger sides, since each side has spare capacity n−Σm and E ≤ n. Then every t lies between the two row counts and the variance vanishes. This constructs the returned witness. Integer square roots rounded down for the chord and up for the witness give rational bounds. Sorting takes O(k log k) comparisons for k strata. There is no loop over the population size.

## Limits and background

The result concerns the specified first-order estimator on fixed finite tables. It does not establish finite-sample log accuracy, independence in trajectories, equilibrium frequencies, the cost of generating a conditional draw or the feasibility of generating any particular table. Summing both event integrals directly, enforcing subquotas, coupling samples or using other controls changes the problem. A zero variance infimum need not be attained by a full-support proposal.

[Bethel on multivariate allocation](https://www.istat.it/en/files/2016/10/Sample-Allocation-in-Multivariate-Surveys.pdf) discusses cost and variance constraints in stratified surveys. [Beh and Morio, section 3](https://arxiv.org/pdf/2611.20831#page=5) address proposal optimization for multiple expectations. Here the additional calculation concerns missing binary pairings for a single signed contrast. No priority claim is made.
