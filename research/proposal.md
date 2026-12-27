# How many conditional inputs can we drop?

Suppose a colleague hands you a cheaper sampler for a finite model. A useful first question is how variable the importance weights would be **under the actual sampling law**. Look at the population second moment C of P/Q under Q, where P is the normalized target and Q is the proposal. A perfect match gives 1. Larger values imply more variable weights. A particular observable can behave quite differently.

## A local check can mislead

Take four binary sites. Each of two independent pairs has three times more mass on equal states than on unequal states. A fully independent proposal for either pair gives C = 5/4. Both pass a limit of 3/2 in isolation. Applied together, these shortcuts give C = 25/16, over the same limit. Keeping a single dependency fixes the problem.

```python
from fractions import Fraction
from rattle_evolve.proposal import moment_bounds

limit = Fraction(3, 2)
weights = [3, 1, 1, 3]
pairs = [(0, 1, weights), (2, 3, weights)]
uniform = ([], [1, 1])
before = [uniform] * 4
after = [uniform, ([0], weights), uniform, uniform]
assert moment_bounds(2, pairs, before) == (Fraction(25, 16),) * 2
low, high = moment_bounds(2, pairs, after)
assert low <= Fraction(5, 4) <= high < limit
```

Accept the proposal under this criterion if the upper endpoint is at most the limit. Reject this proposal if the lower endpoint exceeds the limit. Otherwise increase `bits` or report an unresolved comparison. Run `python -m rattle_evolve --check proposal` after installation. The exhaustive check in `tests/test_proposal.py` uses asymmetric tables and parents in reverse index order.

## Input convention

Number sites in sampling order, starting at zero. All sites take the same number d of states numbered 0 through d−1. Use only strictly positive integer weights. Multiply all supplied pair factors, including repeats. A factor `(i, j, table)` uses entry `table[d*x_i+x_j]`. Isolated sites have uniform target mass independent of the other sites.

Each entry of `rows` is a pair consisting of an ordered list of earlier parents and a flat table. For parents `[b,a]`, the row begins at `(x_b*d+x_a)*d`. The next d weights correspond to child states in increasing order. Normalize each row separately. A root has exactly one row. The checker recomputes every total. Rescaling ratios to integers exactly preserves the law. Rounding probabilities can change the law. In that case implement and certify the rounded proposal.

## Why the bounds hold

Write W for the product of target factors and Z for its sum. For each conditional probability q, bracket the reciprocal using the floor and ceiling of D/q with D = 2^bits. Positivity allows multiplication of the lower factors and of the upper factors. Sum each product against W², then divide by Z² D^n for n sites. Each upper factor exceeds its ideal scaled value by less than one, so the upper bound is at most (1+1/D)^n times the true C.

[Bucket elimination](https://ics.uci.edu/~csp/R48a.pdf) computes all three sums using integer arithmetic. At each step collect factors touching the last remaining site, multiply, sum over its states and pass the resulting table to the next bucket in scope. Cost grows exponentially with the largest scope in this order. `max_cells` limits one such scope, including the site being eliminated. Integer size, combined storage, number of factors and overall runtime can still be large. Use trusted inputs. A budget refusal leaves the scientific question open.

This tests one given proposal and assumes the declared conditional probabilities are faithfully sampled. It establishes neither optimality over all graphs nor an accuracy guarantee for a finite run. To return an improvement, record which dependencies changed, how you verified the resulting law and what it cost to construct, check and sample. Keep a failed shortcut as a regression when redistribution is permitted.
