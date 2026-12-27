# Does a revised distribution predict independent observations better?

Use `rattle_evolve.judge.audit` when you have at least two independent runs for
one scalar target. Each run supplies an original prediction, a revision and a
pilot record. The revision may use its own pilot. Freeze all decisions, including
the choice of method, without looking at any other run in this evaluation.

## Example

A binary forecast puts equal mass at 0 and 1. A researcher revises it to put
all mass on the observed outcome. Scoring on the same observation always gives
a gain of 1/4. In this synthetic example the other runs disagree.

```python
from fractions import Fraction
from rattle_evolve.judge import Run, audit

runs = [Run(str(i), {0: 1, 1: 1}, {z: 1}, {z: 1})
        for i, z in enumerate([0, 0, 1, 1])]
result = audit(runs)
assert result.mean == Fraction(-5, 12)
assert result.pairing_variance == Fraction(2, 9)
```

Each pair of braces maps distinct scalar values to nonnegative masses. Pass
integers or `Fraction` values and combine repeated observations into counts.
Each histogram must have positive total mass. The function normalizes each
histogram separately, so a long pilot receives the same weight as a short one.

`by_run` gives the average gain per origin in input order. `mean` averages these
values. Positive favors the revision. Here the gain against a different run is
1/4 for equal outcomes and −3/4 for different outcomes. Each run has one match
and two disagreements. All four runs contribute, with only four independent
origins. Observations used in many comparisons do not become independent copies.

## What is estimated?

Use the loss convention for the continuous ranked probability score (CRPS).
For cumulative distribution functions F before and G after, judged on pilot
CDF H, the mean loss reduction on its observations is

    g = ∫ (F − G)(F + G − 2H) dx.

This follows by subtracting the two squared deviations from a common observed
step function, then averaging. The implementation sums over the intervals
between distinct support points using rational arithmetic. If an independent
pilot's expected CDF equals the target CDF, the expected reduction conditional
on the two forecasts equals the integral of the difference of their squared CDF
errors to the target. This difference vanishes outside the combined forecast
range. To interpret the result as a difference of two separately integrated
errors, both must be finite, as they are for a target with finite first moment.
See [Gneiting and Raftery, §4.2](https://doi.org/10.1198/016214506000001437).
This objective differs from reconstructing a specific future record or minimizing
absolute CDF distance. See [Thorarinsdottir et al., §3.4](https://arxiv.org/abs/1301.5927).

Declare one origin per independent realization. Adjacent windows of one simulation,
shared starts with a common random influence, or decisions trained on other
evaluation runs can violate independence. Distinct names cannot check provenance.
Within a pilot, correlation affects precision. Verify the correct marginal law
and sampling weights separately. If runs differ in temperature, apparatus or target,
establish comparability before pooling or use separate audits. Do not pick a rule
on these same scores and claim independent validation. The sign of a small mean can
be wrong even when most individual signs are right.

## Sensitivity to the pairing

For even n, `pairing_variance` is the exact conditional variance of the mean gain
if each run judged just its partner in a uniformly random partition into pairs.
The mean of this experiment is `result.mean`. For odd n the mean still uses every
other pilot and the variance field is `None`. For n = 2 there is one pairing.
This variance only measures the assignment of judges on the observed runs. Do not
use it as uncertainty about new runs or as a stopping rule.

For n ≥ 4 even, combine both directions on an edge into wᵢⱼ = gᵢⱼ + gⱼᵢ.
Let rᵢ be its row sum with zero diagonal and S half the total of the row sums.
Subtract (rᵢ + rⱼ − 2S/(n−1))/(n−2) from each edge. The resulting u has zero
row sums. Every matching loses the same constant. Any edge occurs with probability
1/(n−1), two disjoint edges with probability 1/((n−1)(n−3)), and two overlapping
distinct edges cannot both occur. The products over ordered disjoint edge pairs
sum to the sum of squared residual edges, by the zero row sums. Thus the variance
is (n−2) Σᵢ<ⱼ uᵢⱼ² / ((n−1)(n−3)n²). The tests enumerate small matchings independently.

The computation evaluates n(n−1) directed comparisons. Prefer modest discrete
supports. To check an application, retain the original origin identifiers
privately and return a synthetic example with the expected sign, assumptions,
validation cost and any failure. See [how to return a correction](preview.md#returning-a-correction).
