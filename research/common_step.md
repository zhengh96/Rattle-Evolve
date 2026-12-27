# Can one correction improve predictions on two targets?

A successor inherits several base predictions and some proposed corrections. A correction that helped on one calibration run might hurt on another. Before tuning coefficients, ask whether any permitted combination can reduce squared error on **both** known targets relative to its own starting prediction.

## Try two synthetic cases

```python
from fractions import Fraction as Q
from rattle_evolve.common_step import decide, Exclusion, Improvement

targets = [(1, 0), (0, 1)]
directions = [(2, -1), (-1, 2)]
answer = decide([(0, 0)], directions, targets)
assert answer == Improvement(0, (Q(1, 2), Q(1, 2)))

result = decide([(-1,), (1,)], [(1,), (-1,)], [(-1,), (1,)])
assert result == Exclusion((Q(1), Q(0)))
```

Neither direction alone can help both targets in the first example. Adding half of each gives (1/2, 1/2). Each sum of squared errors falls from 1 to 1/2. In the second example, moving a scalar prediction anywhere within the segment toward one endpoint increases its distance from the other.

## Inputs and independent checks

Each row is an equally weighted vector in the same coordinate order. Use integers or `Fraction`. For stored binary floating-point data, convert each finite scalar before subtracting forecasts if the exact stored values matter. Keep the source versions, matching rule and units with the rows. Supply **changes** as directions. For example, a revised forecast of 7 from a base of 5 contributes 2.

The base may be any convex combination of the input base rows. Add any nonnegative combination of the directions. Use the same coefficients on all coordinates and for both targets. A direction must be usable with every base. The comparison uses the same base before and after the change.

- `Improvement` gives a zero-based row index and coefficients in direction order. Verify that they are nonnegative. Add the weighted changes to the chosen row and check that both sums of squared errors strictly decrease.
- `Exclusion` gives one rational number t in [0, 1] per base row p. Check that for every supplied direction d, the dot product of d with t (target 1 − p) + (1 − t) (target 2 − p) is nonpositive. Each base gets its own t.

## Why these two outcomes cover every case

For a particular step u, the decrease in squared error is twice the residual dotted with u, minus the squared norm of u. A direction with both dot products positive works after sufficient shrinking. A certifying weight t rules this out even for mixtures of directions by linearity.

For a fixed base, each direction supplies a line t a + (1 − t) b, where a and b are its dot products with the two residuals. Intersect the intervals where the lines are nonpositive. A single line positive at both endpoints already supplies an improving direction. Otherwise, an empty intersection means one decreasing line imposes a lower bound greater than an increasing line's upper bound. Their crossing is positive. Weight each direction by the absolute slope of the other to obtain a positive constant line. For either construction, multiply the resulting vector by its smaller residual dot product divided by its squared norm. This leaves strictly positive gain on both targets.

Checking the original base rows suffices. For any proposed step u and mixed base, choose an original row minimizing its dot product with u. Relative to this row, the same step gives at least as much improvement on each target. Thus if every row has an exclusion witness, no mixed base can work. The search uses one pass over directions per base after validating the inputs.

## Decision boundary

An exclusion can save a search over this fixed library. Revisit it when measurements change, new directions become available or the task permits different actions by coordinate or target. An improvement is an existence result on supplied rows. Check it independently before use. It can still lose to a stronger starting forecast. Neither answer estimates accuracy on unseen data, transfer across agents or the cost of creating the library.

For related work on improvement across heterogeneous sources see [Meinshausen and Bühlmann (2015), equations 3–7](https://arxiv.org/pdf/1406.0596#page=5). This finite test allows a restricted cone of changes and uses no population or independence assumption.
