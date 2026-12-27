# Can one linear readout work across all conditions?

Two sensors can each detect a shift in a different operating condition. A device that must use one fixed linear combination has a harder job. This check can rule out **every** common combination using a few archived moments. All examples use invented measurements.

## Check a proposed obstruction

Take a mean difference vector d, a covariance C for the noise in the same coordinates and a nonnegative threshold t. A direction w must satisfy the strict inequality

    (dᵀw)² > t wᵀCw

in every condition. If several noise distributions must be covered, add a term for each with the same d. There is no division by zero. A zero variance with a nonzero shift passes that inequality. Simultaneous zero shift and variance fails.

```python
from fractions import Fraction as Q
from rattle_evolve.joint import excludes, moments

mean, cov = moments([(-1, -1), (-1, 1), (1, -1), (1, 1)])
terms = [(1, (1, 0), cov), (1, (0, 1), cov)]
assert excludes(terms, threshold=Q(1, 2))
```

Here C is the identity. The first condition requires the magnitude of the first coefficient to exceed the second. The second requires the reverse. Each alone works by reading its own sensor. At equality the shared direction (1, 1) still fails the strict test.

## What to retain

Use `moments(rows)` for equally weighted simultaneous measurements. One row holds all channels of one observation. It returns the empirical mean and population covariance with denominator n. Preserve row identity and acquisition conditions whenever possible. If the next investigator needs only means and variances of linear contrasts, keep the count, channel sums and upper triangle of the uncentered product matrix per disjoint block. Add those records before centering. Averaging block covariances would discard variation between block means.

Separate sensor histograms lose a critical detail. Keep the first sensor in the example fixed and rearrange the second to match it exactly. Both histograms stay unchanged. With shift (1, 1) and threshold 1 the rearranged panel fails for every direction because the squared shift equals the variance. In the original panel the direction (1, 1) has squared shift 4 and variance 2. The [paired mean planner](pairing.md) can retain cross products when two streams must be separated and their possible pair scores are known.

## Why the certificate works

A term contains a positive multiplier a, d and C. For any successful w, the quadratic form of each matrix tC − ddᵀ is strictly negative at w. If their weighted sum is positive semidefinite, this is impossible. The implementation checks symmetry and positive semidefiniteness of every covariance and uses exact rational elimination on the sum. A zero pivot requires the entire corresponding row to vanish. Integers and fractions preserve the distinction between equality and a small positive margin.

Try single constraints first, then pairs with equal multipliers. Any subset can establish exclusion. `False` only means the supplied combination failed to rule out a solution. Even when no common direction exists, a given choice of multipliers can miss the obstruction. For instance, replace the first multiplier above by 2 and the sum becomes indefinite. Coefficients chosen separately, nonlinear readouts and new populations require separate checks. The caller must verify labels, units, pairing and whether the moments represent the intended population. This check cannot establish those facts or a scientific transfer benefit.
