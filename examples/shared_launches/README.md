# How many shared launches can a decision require?

Consider two panels of size d. A launch gives one score in [0,1] on one member at unit cost. Draws are independent across members and IID within each member. All cross-panel pairs are tested. If the two means of a pair satisfy p + q ≤ 2m, the probability of rejecting that pair must be at most α. Other members' laws remain unrestricted.

The requested action is to reject all pairs whenever every purchased score is at least u, where 0 < m < u ≤ 1. This requirement applies to every realization of the schedule and every favorable data path. Abstention on any other path is allowed. Count each launch once, even when it informs several pairs. The budget is a hard limit on every path. These are marginal error limits. They also control wrongly rejecting the entire union null by rejecting all pairs, since at least one pair would be true. The probability of at least one false individual rejection can still exceed α.

Choose the error guarantee before the first observation. The default averages over the investigator's independent random seed. The stricter option requires validity for every fixed seed, including all external random choices of an adaptive procedure. Conditioning on the final allocation after observing the data is a separate problem.

## Run the synthetic example

From a checkout with Python 3.12 or later, run

~~~sh
python examples/shared_launches/launches.py
python examples/shared_launches/test_launches.py
~~~

With five members on each side, m = 1/2, u = 3/4 and α = 1/20, the minimum total is **38** if error averages over the seed and **40** if it must hold separately for each seed. This is the price of guaranteeing an action on favorable paths. It gives no lower bound on how often that action will occur in a real experiment.

From the example directory

~~~python
from fractions import Fraction as F
from random import SystemRandom
from launches import allocation, budget, risk

d, ratio, alpha = 5, F(2, 3), F(1, 20)  # ratio = m/u
total = budget(d, ratio, alpha)
seed = SystemRandom().randrange(2*d)
left, right = allocation(d, total, seed)
assert sum(left + right) == total
assert risk(d, total, ratio) <= alpha < risk(d, total-1, ratio)
~~~

Draw the seed once before observing scores, record it, and commit to the returned counts. For each pair reject if all observations on its members reach u. No observations on a member means it supplies no condition. A cherry-picked seed or reroll after failure can invalidate the guarantee. When validity is required for each fixed seed, call both budget and risk with `conditional=True`. At that price any listed assignment works. The code uses exact fractions and is intended for moderate counts. Near ratio one, large powers can be expensive.

## Lower bound including adaptive designs

Write r = m/u. Consider the transcript with every score exactly u. For a fixed seed let the counts on a pair be a and b. Make all other members constant u. On each tested member use just 0 and u, with probability r of u. This is a null distribution. Conditional on the seed, the procedure follows that transcript with probability r raised to a+b, even if it decides what to purchase next from past results. The guarantee forces rejection there.

Choose a perfect matching. The sum of the d pair counts on the transcript is at most the budget T. The decreasing, piecewise linear interpolation of the integer sequence r^n is convex. Average over the matching and the random seed, then apply Jensen's inequality. At least one pair has marginal error at least

    r^n (1 − f + f r),    n = floor(T/d),    f = T/d − n.

Each pair can have its own adverse null distribution. No single joint law needs to realize all these lower bounds at once.

## Attainment

Give every member floor(T/(2d)) launches. Allocate the remainder to one side first, at most one extra per member, then to the other. Choose the first side by a fair coin and choose a uniform cyclic offset to order the members. One integer uniformly drawn from 0 through 2d−1 specifies both choices.

Every pair has n or n+1 launches with the same probabilities 1−f and f. Conditional on a particular pair total, its two counts are equal or differ by one, with either ordering equally likely for an odd total. Let x and y be the probabilities of scores at least u. Markov's inequality gives x+y ≤ 2r. The probability of rejecting this pair given total 2k is (xy)^k. For total 2k+1 it is (xy)^k (x+y)/2. Both are at most r raised to that total. The lower bound is attained.

## If each seed needs its own guarantee

For fixed counts a,b the sharp error is the maximum of x^a y^b on [0,1]² subject to x+y ≤ 2r. Distributions on 0 and u realize the maximum. For a ≥ b and a+b positive the maximizer has x = min(1, 2ra/(a+b)) and y = 2r−x. Zero exponents contribute one. At fixed total this maximum is minimized by splitting the counts as evenly as possible. For any x ≥ y the product assigning the larger exponent to x increases with exponent imbalance. The worst product is nonincreasing when adding a launch.

For every fixed seed a matched pair gets at most floor(T/d) observations on the favorable transcript. Use that pair's maximizing distribution in the preceding lower-bound argument. Every assignment above meets this bound since it balances each pair and gives at least that many observations.

## Why the conditioning matters

Take d = 1 and r = 3/4. Observe each member once. Let I and J indicate whether the two observations reach u. Buy one more observation on the left with probability 1/2 + (I−J)/3 and otherwise on the right. Reject only if all three observations reach u.

Given that the last purchase was on the left, the rejection probability is x²y / (1 + 2(x−y)/3). Since x+y ≤ 3/2 this is at most 3xy/4 ≤ 27/64. Interchanging x and y gives the same bound for the other final allocation. Yet with external randomness fixed, the last purchase on the favorable transcript is determined. Its worst null error is 1/2, attained by giving that member high probability one and the other high probability one half. Thus an error limit of 9/20 separates the two guarantees.

## Reuse limits

The same proof works if the tested edges contain a perfect matching on both panels. Unequal prices, dependencies between scores, different thresholds by pair, and guarantees about power need a new argument. This example does not handle historical error budgets or prescribe a real sampling rate. To return an extension, retain the decision rule, the law of the draw, any rejected transfers and an independent check of the proposed minimum. See the [transfer guide](../../research/transfer.md).
