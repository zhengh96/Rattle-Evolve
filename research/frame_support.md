# Could these frames yield the reported free energies?

You have the reported free energy of each state relative to one reference and
the state energies on a finite list of frames. The subsampling rule was lost.
Should you spend time reconstructing it?

Try this sufficient test for incompatibility first. It permits arbitrary
nonnegative weights, including dropping frames, with a common mask and the
same weights for all states. A positive result means that switching among
those choices cannot recover the target within your error budget. Check
the input version, state and frame identities, units, offsets, sign and
estimator before drawing conclusions about how the records were produced.

## Synthetic example

```python
from fractions import Fraction
from rattle_evolve.frame_support import obstruction

z = [0, 0, 0]
rows = [[0, -1, 3], [0, 3, -1]]
hit = obstruction(z, rows, max_rt=1)
print(hit)  # state 0, frame 0, gap 1, terms 2
print(obstruction(z, rows, max_rt=1, error=Fraction(1, 5)))  # None
```

On the first frame state 1 beats state 0 in exponential weight by a
factor of at least exp(1). On the second, state 2 does. Neither competitor
wins on both frames. But together their sum always exceeds twice state
0's weight. No common frame weighting can give all three the same total.
Allowing more error makes this test inconclusive.

Use Python integers or Fractions. For decimal sources use
`Fraction("0.1")` to preserve the reported decimal. If there is additional
measurement or roundoff error, include it explicitly. All data, the ceiling
on RT and the absolute error bound must use a single energy unit. The
obstruction uses zero-based indices, keeping the first row at a tie.
Rows may be streamed, each with every state in target order.

## Why this works

For reported values z_i (state minus reference), energies E_ti and thermal
energy T = RT, the single-reference exponential estimator requires that

    sum_t w_t exp((z_i - E_ti) / T)

have the same positive value for every column i. Reference energies can
be absorbed into the frame weights. A common shift of all targets only
multiplies the totals by a common factor. A different normalization for
each state would change this requirement.

Write r_ti = z_i − E_ti. For each column i compute

    D_i = min_t [max_j r_tj - r_ti].

Return the largest such gap and its minimizing frame if the check succeeds.
The minimizing frame is the tightest row for this test. Recheck the lower
bound on **every** row before relying on the result.

Let e bound the absolute error on each residual r_ti. Add the separate
uncertainties on z and E if both may vary. On every row a competing
column beats i by at least D_i − 2e when this difference is positive.
For m states and an upper bound U on T, set x = (D_i − 2e)/U.
If x > 0 and exp(x) > m − 1, the sum of all other columns exceeds
(m − 1) times column i on every row. This strict inequality survives any
common nonnegative weighting with at least one positive weight.

The code compares the rational sum of x^k/k! from k = 0 through the returned
degree to m − 1. All omitted terms are positive. It stops at degree 40,
so a near tie may go unresolved. It stores one minimum per state.
Arithmetic cost also depends on the bit lengths of the numbers.

## What to preserve

Save a versioned state map, aligned rows, units, preprocessing, reference
definition, uncertainty model and selected indices alongside the estimates.
Unaligned marginals lose the fact that the winning competitor can change
from row to row. If there is no obstruction, a direct replay or a stronger
feasibility analysis is still needed. A successful replay alone does not
establish equilibrium, coverage of missing states, or historical provenance.

This check applies to one sampled reference with a shared exponential
average. For background on multistate reweighting see
[Shirts and Chodera (2008)](https://doi.org/10.1063/1.2978177).
A multistate archive requires a justified mapping to the common-weight
equation above. State-specific corrections and different frame masks
must be handled separately.
