# Can one extreme energy hide differences among the other states?

Run this before reusing a multistate Bennett acceptance ratio (MBAR) implementation or changing how it reads reduced potentials. A solver can converge on a table whose relevant differences were already lost during preprocessing.

## Try a real fit

The checker uses the Python standard library. This adapter also requires NumPy and [PyMBAR](https://github.com/choderalab/pymbar). It calls the solver on six small synthetic tables and reports each result separately.

```python
import numpy as np
from pymbar import MBAR
from rattle_evolve.fit_stress import check

def fit(rows):
    energies = np.array(rows, dtype=np.float64)
    model = MBAR(energies.T, np.ones(len(rows), dtype=int))
    return model.f_k, model.W_nk

for result in check(fit):
    print(result)
```

Use 3 to 64 states, with 11 by default. Each row is one sample from the state with the same index. Columns are states. The solver returns the dimensionless shifts and sample-by-state weights in that order. Both are converted to binary64. Offsets may have a common additive constant. A solver that explicitly abstains may return None. Malformed output and solver exceptions interrupt the check. Run only an adapter you trust.

A pass requires the largest absolute error in any pairwise shift difference and any weight to be at most 1e-10. The tool accepts real numeric scalars, compares the binary64 outputs to the numerical reference using exact fractions and rounds only the reported errors. A contrast error too large for binary64 displays as infinity and fails. The check is a numerical regression test. It does not establish a physical tolerance, convergence of a simulation, or accuracy on other tables. The package's command-line self-check uses a synthetic solution, so run your actual adapter too.

## Why two spacings?

Subtracting the first entry of each row can destroy small differences if that entry dominates the magnitude of the others. Subtracting a maximum later inside a log-sum-exp cannot recover them. A test with evenly spaced half units can pass by accident. At 2⁴⁴, a spacing of 1/2 aligns with the floating-point grid and 21845/65536 does not. Both spacings are exactly representable. The checker tries both at 1000, 2⁴⁴ and 2⁷⁰.

For k states, the row at sample i and state j is the cyclic entry at (j−i) mod k plus the column offset. Entry r is r times the chosen spacing, except entry k−2, which has the high value. The offset is j/8 for the first two magnitudes and zero at 2⁷⁰. These choices keep the stored inputs exact. At the proposed state shifts equal to the column offsets, the unnormalized weights are cyclic permutations of the same exponentials. Each row and column has the same sum. Row normalization therefore solves the equal-count [MBAR equations](https://arxiv.org/abs/0801.1426). The numerical reference evaluates the small exponentials directly. The extreme term is below exp(−999) and each row includes a unit term.

## When a panel fails

Keep the original inputs. Test an independent solver and repeat the comparison with only the centering operation changed. Inspect the matrix actually used by the solver. Subtracting the minimum of a row can help in this example. Check which terms participate before generalizing the change. A storage format that omits the first entry because it is always zero may need that very convention.

For a real dataset, check [fit uncertainty from the original table](contrast.md) separately from [changes introduced by storage](archive.md). To contribute a new case, send a minimal synthetic input, an independently derived answer, the program version and the result with and without the intervention. Include any passing case that rules out a broader claim.
