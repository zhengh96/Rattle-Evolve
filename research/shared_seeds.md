# How many independent seeds do I need before ruling out a two-way signal?

Suppose you can test a proposed move in two directions. Running both on one random draw saves setup time. An unusually favorable draw can help both directions, so two measurements on that draw may supply only one opportunity to detect an exception. Decide how many of each kind to buy **before** the experiment.

## Contract

Each fresh seed produces an independent pair (X,Y) from the same unknown joint law. These are finite nonnegative weights. Dependence within the pair is arbitrary. Fix a target t and call the law viable if there is a common real multiplier z > 0 with

    E min(1, z X) >= t     and     E min(1, Y/z) >= t.

Fix one common ceiling s, 0 < s < t < 1. On a given seed buy X alone, Y alone or both. Count one exception if **any measured** weight strictly exceeds s. With at most K exceptions in all, veto the proposed move. Otherwise abstain. This rule controls the probability of vetoing a viable law at the chosen risk. No rule required to veto with certainty in all these cases can improve the price.

Fix s, K, t, risk and the whole allocation independently of the confirmation observations. Keep valid zero weights. Missing evaluations cannot be silently replaced by zeros. Do not reuse the same draw as a fresh seed, fit the ceiling to the confirmation data, stop adaptively, or interpret abstention as evidence of viability. The result gives no lower bound on how often this rule detects a weak signal. It makes no equilibrium or physical accuracy claim.

## Synthetic example

```python
from fractions import Fraction as Q
from rattle_evolve.shared_seeds import plan

p = plan(Q(1, 10), Q(2, 5), 2, costs=(4, 4, 5), max_seeds=40, risk=Q(1, 8))
assert p is not None
assert (p.forward, p.reverse, p.shared, p.cost) == (2, 2, 10, 66)
assert (p.each_required, p.total_required) == (12, 14)
assert plan(Q(1, 10), Q(2, 5), 2, costs=(4, 4, 5), max_seeds=13, risk=Q(1, 8)) is None
```

Buy two forward-only, two reverse-only and ten joint draws on **14 distinct seeds**. That gives 12 observations per direction. Buying only 12 joint draws saves six units but violates the error limit when both weights move together. With 13 or fewer available seeds no allocation can meet the contract.

Supply prices as a plain tuple of positive integers for the three choices in that order. Use exact fractions for ceiling, target and risk, where 0 < risk < 1. The last two result fields are necessary counts, including shared observations on each side. The first three are disjoint purchase counts. The objective is total price. Ties prefer fewer seeds and then the lexicographically smallest purchase counts. The implementation uses exact integers. Size the cap to actual availability since very large counts, exception allowances or rational denominators can make exact powers expensive.

## Why just three scales suffice

Write f, r and h for the three purchases. At fixed z put a = sz and b = s/z. A forward observation at or below the ceiling contributes at most min(1,a). Its complement contributes at most one. Thus the probability of being clean is at most

    q(a) = (1-t)/(1-a)    if a < t,    or 1 otherwise.

The reverse bound is q(b), and the joint bound is their minimum. All three are attainable by the same law. With a fresh uniform U set X = s when U <= q(a), and X = 1/z otherwise. Set Y = s when U <= q(b), and Y = z otherwise. This law is viable and exactly attains each clean probability. The veto event increases with every clean indicator, so independent seeds with these probabilities maximize its chance. Taking the worst scale covers every viable law.

By swapping directions consider a >= b. Then b = s²/a. Group A contains the forward-only seeds and group B the other seeds. Use A and B for their counts. Beyond a = t the A seeds are all clean and the B clean probability decreases. On s < a < t set u = (t-a)/(1-t), v = (t-b)/(1-t). These are the odds of an exception in each group.

For completeness, let E(i,j) be the coefficient of w^K in (1+u w)^i (1+v w)^j. The derivative of the veto probability with respect to a single clean probability is the chance of exactly K exceptions among the other seeds. Differentiating in log a and removing the common positive factor q(a)^A q(b)^B, the sign is that of

    A a/(1-a) E(A-1,B) - B b/(1-b) E(A,B-1).

For A,B positive and K < A+B, both terms are positive before subtraction. Assign integer J relative probabilities proportional to

    choose(A,K-j) choose(B,j) (v/u)^j

over the feasible values j. Let its mean be m. The ratio A E(A-1,B) / [B E(A,B-1)] is (A-K+m)/(B-m), by expanding the coefficients. Its denominator is positive. This ratio increases weakly with m. Differentiating m in log(v/u) gives the variance of J, which is nonnegative. As a increases, v/u increases and so does the remaining factor a(1-b)/[b(1-a)]. Thus the sign can only change from negative to positive. The maximum on the closed interval is at an endpoint. With one group empty monotonicity is immediate, and when K >= A+B the veto is certain.

At z = 1 the worst clean probability on every seed is q(s). At z = s/t and t/s only one direction can be exceptional, with clean probability q(s²/t). This proves that the worst probability is the largest of three binomial probabilities of at most K exceptions. The distributions attaining them may differ.

## Least price under a seed cap

Invert each binomial tail at the requested risk by integer comparisons. Let L be the minimum total count at the center and M the minimum count for each direction at the outer scales. L >= M. Feasibility is exactly

    f+h >= M,    r+h >= M,    L <= f+r+h <= max_seeds.

For fixed h start with f = r = max(0, M-h). Fill any remaining deficit in L using the cheaper single direction. Feasible h starts at max(0, 2M-max_seeds). There is no reason to exceed L. The cost is linear between its possible breakpoints 2M-L, M and the interval endpoints. All are integers, so comparing these candidates suffices even with a binding cap.

To review an application, save the design, units, dependence assumptions and the rule for a failed evaluation before drawing. Return the actual distinct seed count, exception count, abstentions and any discrepancy in those assumptions. Removing the module and returning to a previous release has no effect on stored draws.
