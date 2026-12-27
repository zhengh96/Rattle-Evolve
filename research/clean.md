# How much must I check before accepting a binary total?

A previous run classified every item as zero or one. The result you want to keep is the **total number of ones**. You can inspect individual labels from a new run. Accept the historical total if all checks agree. Abstain at the first discrepancy. What is the smallest budget that limits the probability of retaining a total wrong by at least a specified amount?

## A synthetic decision

Six items previously failed and six passed. A change of two or more in the total is unacceptable. For this small illustration allow a false acceptance probability of one third on every fixed configuration of current labels.

```python
from fractions import Fraction
from rattle_evolve.clean import plan

p = plan(zeros=6, ones=6, gap=2, risk=Fraction(1, 3))
assert p.budget == 5
assert p.expected == Fraction(14, 3)
assert set(p.mixture) == {(2, 2, Fraction(1, 3)), (2, 3, Fraction(1, 3)),
                          (3, 2, Fraction(1, 3))}
```

Choose one of those three allocations with equal probabilities **before** inspection. For a triple `(a, b, probability)`, draw a uniform subset of a historical zeros and independently a uniform subset of b historical ones, without replacement. Inspect the chosen rows. Two changes confined to one class escape two checks with probability 6/15 and three checks with probability 3/15. The mixture misses them with probability one third. Always taking the cheapest allocation would exceed the limit.

For a general plan, use exact weights. One way is to scale by the least common multiple of their denominators and take one uniform integer below that denominator. Select the interval of that length partition corresponding to the chosen weight. Record the actual randomization. The limit averages over allocation and row selection. A deterministic rank, a convenient allocation or a new choice after seeing discrepancies does not carry this guarantee.

## Contract and limits

* Fix the reference, population and first unacceptable absolute count change `gap` in advance. For an allowed absolute mean error of at most e on N rows, use floor(N e) + 1 with exact arithmetic. If this exceeds N, no checks are needed.
* Fix all free information before the audit. For each such fixed input, require the risk limit for **every** current table. Only the auditor's independent randomization is averaged over. A query returns exactly one correct, stable label at unit cost. Physical constraints that exclude some tables can reduce the minimum.
* The risk is the probability of a false acceptance under any fixed current table. It is not a conditional probability of being wrong given acceptance. Opposite changes can cancel. To limit individual errors after corrections see [inspection](inspection.md). If you must produce an estimate even after a discrepancy, see [recheck](recheck.md).
* The hard budget counts checks. The expectation is for a perfectly matching table. Neither includes the cost of resolving an abstention. Use Python integer counts and an integer or Fraction risk in [0, 1). Exact binomial coefficients can be expensive for large gaps.

Why fix the free information? Suppose two historical labels are zero, the first unacceptable change is one and the risk limit is 1/10. Both rows must be checked in the worst case. Now suppose a free random signal points to the changed row with probability 9/10 when exactly one changes, and is uniform otherwise. Every table remains possible for either signal value. Checking just the indicated row works if risk is averaged over that signal, but can fail with certainty for a particular signal and table. That is a different guarantee.

## Why the budget is sharp

On the matching table let D be the random number of distinct checks of a reference class of size n. If n is below the gap k this class cannot supply k changes. Otherwise hide k flips uniformly in the class, independent of the policy. Until the first hit the policy receives the same answers as on the matching table, even if it chooses rows adaptively. The average chance of missing all flips is the expectation of

    f(d) = choose(n − d, k) / choose(n, k).

At least one fixed placement has miss probability that large. Since the matching table must always be accepted, that placement gives a lower bound on worst false acceptance. The successive drops of f are choose(n − d − 1, k − 1) / choose(n, k) until f reaches zero. These drops decrease or stay constant. The linear interpolation of f is convex, so the mean check count in this class must reach the first crossing x of the risk level. Add the two class requirements. Their sum is a lower bound on the expected checks on a match, and its ceiling bounds the hard budget from below.

Round each crossing to its two adjacent integers with expectation x. Use opposite ends of the same uniform interval for the two upward roundings, keeping the sum below or at the ceiling. This gives the returned mixture. Uniform selection in each class makes the miss probability for *each* fixed set of k flips equal to the interpolated value. Any unacceptable total contains at least k flips of one direction. Missing all changes requires missing that set. The construction attains both lower bounds.

For related optimization over hidden error placements in stratified sampling see [Higgins, Rivest and Stark (2011)](https://doi.org/10.2202/2151-7509.1031). The argument here concerns a binary total with the option to abstain. The small cases in `tests/test_clean.py` check every cheaper pair of sample counts and the convex mixtures that could improve their risks.
