# How much can archiving change a future MBAR fit?

Suppose you have already evaluated a sample in every state. A later researcher may select a time segment and refit with new weights. Audit the actual reconstructed table while you still have the original. You can apply the resulting radius to later **matched** fits without repeating the audit.

```python
from fractions import Fraction as F
from rattle_evolve.archive import audit, ticks

source = [(10, 10, 10), (0, F(2, 5), F(11, 20))]
step = F(1)
codes = [ticks(row, step) for row in source]
restored = [[step * n for n in row] for row in codes]
report = audit(source, restored)
assert report.spread == F(11, 20)
assert report.radius == F(11, 10)
assert audit(source, [(0, 0, 0), (0, 0, 1)]).spread == F(17, 20)
```

Use Python integers or fractions in dimensionless units and a list or tuple per row. To audit a stored binary64 value, use `Fraction.from_float` on the actual float. Arithmetic performed before conversion may already have lost information. Both tables must have identical row and state order and multiplicities. Preserve identifiers, sampling labels, chronology, state definitions, unit conversions, input versions, grid step and reconstruction instructions separately. The function checks dimensions and reads two ordered streams once. It cannot check identities or authenticate a prior audit.

## What the result covers

For each later query pick the same rows and columns on both sides, keeping at least two states. Use the same nonnegative row weights of positive sum and positive target masses summing to that total. The two tables must be finite. You can add the same exact offset to any corresponding entry on both sides. Any contrast between two fitted offsets at the exact solutions changes by at most `radius`. Add radii when subtracting two contrasts. If the combined interval crosses your threshold, keep the decision open or use higher precision. A failed tolerance does not prove the actual error is large.

The bound covers agreement of finite equations. It does not establish equilibrium, independence or physical accuracy. Selection or reweighting based on the reconstructed energies can change the query and invalidate the comparison. Allow separately for solver error and for any additional rounding. See [contrast](contrast.md) for a residual check of a fixed candidate with unit sample weights and positive integer counts.

## Why this works

For the multistate Bennett acceptance ratio equations ([Shirts and Chodera, Eq. 11](https://arxiv.org/pdf/0801.1426)), give row $i$ weight $w_i$. Let $n_j$ be the target masses and $U$ the reduced potentials. In each row, normalize $n_j\exp(f_j-U_{ij})$ over states and require the weighted column sums to equal $n_j$. The weighted sum of log normalizers minus $n^\top f$ has this balance as its stationary condition. It is strictly convex modulo constants because every normalized row has full support. Up to a finite constant it grows at least as fast as the minimum target mass times the range of $f$. Hence an optimum exists and all contrasts are unique.

Write $E$ for restored minus original potentials. The reported spread $d$ is the largest range of errors within one row. Sort the changes in the fitted offsets. A consecutive gap greater than $d$ would increase the odds of the upper group relative to the lower group on every row, since each upper logit would gain more than every lower logit. This would increase the weighted total mass of the upper group, contradicting its fixed target. Summing at most $k-1$ consecutive gaps gives the radius $(k-1)d$ for $k$ states. Removing rows or columns cannot increase the spread.

## Optional integer representation

`ticks(row, step)` minimizes the within-row error range among grids of that positive step with integer ticks. A common shift is immaterial. Fix the first tick to zero and subtract the first entry. The remainders lie on a circle of circumference one step. Any real interval covering representatives of all remainders must have length at least one step minus their largest circular gap. Cut at that gap and round the remainders beyond it up, leaving the others rounded down. The signed errors realize the lower bound. Ties use the greatest left endpoint. Among $k$ gaps the largest has length at least one step divided by $k$. Thus a step $s$ gives spread at most $s(1-1/k)$ before any further loss. This minimizes a row error range, with no claim about storage size or typical fit error.

## When a local record loses the answer

Take three unit-weight samples in states 0, 1 and 2, each with unit target mass. Keep only differences to immediate neighbors of the sampled state. Two tables can have identical saved differences. Start with all zeros and then set only the first sample's potential in state 2 to $-\log 6$. The first two fitted offsets are equal by symmetry. With these fixed to zero, $x=\exp(f_2)$ solves $6x^2+x-2=0$, so the endpoint contrast changes from zero to $-\log 2$. Storing every adjacent difference on every row would preserve the full row up to a constant. No hypothesis about physical realization is needed for this finite-table example.
