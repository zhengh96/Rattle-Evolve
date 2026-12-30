# Will a new heat bath help every planned reading?

A colleague wants to merge two candidate pools. The long-run variance decreases for every state indicator and every pairwise difference. Can a later researcher safely inherit that decision for any weighted combination?

## Check a decision

At equilibrium let A[z,i] be the joint mass of drawing pool z and being in state i. Each step draws z conditional on i, reports the mean of each reading over that pool, then independently redraws the state from its exact conditional law given z. The reported mean uses **all** candidates. If you report only a selected state, see [pool](pool.md) for a different question.

```python
from rattle_evolve.readout import compare

fine = [[1, 1, 1], [1, 1, 2], [1, 2, 1]]
merged = [[2, 2, 3], [1, 2, 1]]
indicators = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
one = compare(fine, merged, indicators, steps=1)
long_run = compare(fine, merged, indicators)

def variance(matrix, c):
    return sum(x*y*v for x, row in zip(c, matrix) for y, v in zip(c, row))

print(one.worse)  # None
print(long_run.worse)  # a direction of strict increase
for matrix in (long_run.baseline, long_run.candidate):
    print(variance(matrix, (-8, 7, 0)))
```

The long-run variances for this particular contrast are 846917/1038180 and 220625/270193, in that order. The second is larger. The program may return another valid direction. Its sign and magnitude are arbitrary. Validate it by applying the same coefficients to both matrices.

* Supply nonempty rectangular lists or tuples of integers or fractions.Fraction values. Include failed and repeated candidates with their true masses. Overall table scales may differ. Normalizing each pool separately can change the experiment.
* Both tables need connected support, the same state order and equal normalized column totals. Check state identities and how the pools arise independently. Matching totals alone cannot establish those facts.
* Each row of readings gives one function of state. To compare only a particular contrast, supply just that row. For all differences relative to one reference, supply the corresponding differences. A counterexample in an unrestricted span need not fit constraints on allowed signs or weights.
* `steps=n` returns n times the covariance of a stationary n-step mean. Divide by n to recover covariance. Omit it for the limit of that scaled matrix. For each horizon, `worse is None` means the candidate has no larger variance on **any linear combination of the supplied rows**, including ties. Reverse the inputs to check the other direction.
* This calculation requires small finite models. Up to 64 reading rows are accepted. State matrices are dense, the finite calculation iterates over the requested steps and exact fractions may grow rapidly. It does not cover a fixed starting position, noisy fitted masses, state-dependent costs, non-heat-bath selection or the finite-sample risk of a nonlinear transformation such as a log ratio.

## Derivation and independent verification

Write R and M for the diagonal matrices of row and column sums. The state transition is P = M⁻¹ Aᵀ R⁻¹ A. Let π be the normalized column masses and F the centered readings with states in rows. Given the pool, the incoming and outgoing states are independent draws from the same distribution. Consequently the lag-j covariance of pool reports is C(j+1), where C(k) = Fᵀ diag(π) Pᵏ F. The lag shift includes j = 0. Reversibility gives symmetric matrices.

For n steps, sum C(1) and twice the terms (1−j/n) C(j+1) for 1 ≤ j < n. For the limit, solve (I−P+1πᵀ) H = F. The result is Fᵀ diag(π) [2(H−F)−PF]. Connected support and the self loops ensure convergence. Completing squares in baseline minus candidate either proves positive semidefiniteness or constructs a negative direction. A zero diagonal with a nonzero cross term already yields such a direction.

An independent implementation can work directly on pools. Use transition R⁻¹ A M⁻¹ Aᵀ and readings R⁻¹ A F. In this representation start at lag zero. See the installed `tests/test_readout.py` for a three-step enumeration. When contributing a failure, include a shareable table, the actual report, the horizon and an independent calculation. Keep private inputs out of the report.

[Delmas and Jourdain](https://arxiv.org/abs/math/0611949) analyze recycling within a sampler. [Neal and Rosenthal](https://arxiv.org/abs/2305.18268) compare reversible chains on common state functions. Here the conditional report itself changes with the pool definition.
