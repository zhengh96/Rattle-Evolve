# How much error can a grouped sampling plan incur?

Suppose a laboratory stores four equally sized trays of four readings. Opening a tray costs two units. Reading a value costs one more. There are eight units available. Compare a census of one tray with reading two values in each of two trays. Both estimate the mean of the sixteen stored values.

```python
from fractions import Fraction as Q
from rattle_evolve.group_risk import Plan, audit

one = audit(4, 4, 2, 8, (Plan(1, (4,), (1,)),))
two = audit(4, 4, 2, 8, (Plan(1, (2, 2), (Q(1, 2), Q(1, 2))),))
assert (one.maximum_cost, two.maximum_cost) == (6, 8)
assert one.loss(0) < two.loss(0)
assert two.loss(1) < one.loss(1)
assert two.bounds(Q(1, 4), Q(3, 4)) == (Q(5, 24), Q(7, 24))
```

If the fraction of variance between trays is below 1/5, the single tray has lower expected squared error. Above 1/5 the two-tray plan wins. At the threshold they tie. When nothing is known about that fraction, the two-tray plan has a smaller worst-case error multiplier. The comparison is sensitive to which estimand and cost model are relevant.

## Input and interpretation

Call `audit(groups, runs, setup, budget, plans)`. Use at least two groups with the same number of readings per group, also at least two. Charges and dimensions are integers. Supply a tuple of `Plan(chance, counts, weights)`. Each chance is a probability. Each count is the number of distinct readings in one visited group. Weights apply to the sampled **group means**, can be signed, and sum to one in each plan. Use tuples for counts and weights and exact integers or fractions for probabilities and weights.

Select one plan using the given probabilities, which must sum to one. Uniformly permute the groups. Visit the first groups in that permutation with the indicated counts in order. Sample uniformly without replacement in each, independently across groups. Each branch must fit the budget, including any listed with zero probability. The returned maximum charge considers only positive-probability branches. The mean charge averages over the plan probabilities. All visits and readings are charged, even those with weight zero.

The result describes expected squared error **over sampling** for a fixed population. Divide total squared deviations by the full population size. When this variance is positive, `loss(share)` gives the design mean squared error divided by that variance. Use `bounds(low, high)` when the share is only known to lie in a closed interval. The property `worst` takes the entire interval from zero to one. A constant array has exactly zero error, and no share needs to be supplied.

## Derivation and failure conditions

Write A for the variance of the G group means and W for the average within-group variance. Both use population denominators. Total variance is A + W. Distinct means in the random permutation have covariance −A/(G−1), since their sum is fixed. Thus the between-group term has coefficient (G Σ wᵢ²−1)/(G−1). The same calculation inside a group of size R gives multiplier (R−n)/(n(R−1)) for its sample mean of n observations. Conditional errors across groups are independent. Weighting and averaging gives within-group coefficient Σ wᵢ²(R−nᵢ)/(nᵢ(R−1)). Average both coefficients over the plan probabilities. The normalized error is linear in the share A/(A+W), so interval endpoints suffice. Arrays with variation only across groups or only inside groups attain the two extreme coefficients.

This calculation needs no assumption of independent physical measurements. It does need the specified randomization. Decline if visits depend on observed values, group sizes vary, eligible records are missing, or fees depend on outcomes. Do not interpret the result as uncertainty about a different population or as a bound on one realized error.

## Independent check and return

Run `python -I -m rattle_evolve --check group_risk` after installation. The installed test suite includes a separate enumeration of all ordered group selections and combinations of records for small synthetic designs. Record the version, your design, cost definition and decision. If you find a discrepancy, supply a synthetic array, the enumeration and both results. Remove the isolated installation to roll back.
