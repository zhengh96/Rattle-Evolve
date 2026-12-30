# Can changing the selection rule meet a variance target?

If each step reports the mean over the pool, see [compare conditional reports](readout.md). This page concerns the state that gets selected.

Use this before spending more effort tuning which **one** candidate to keep. The candidate generator, including duplicate and failed proposals, must already have a known finite law. The observable is membership outside a distinguished state, numbered zero.

```python
from fractions import Fraction as F
from rattle_evolve.pool import optimize, certify

a = [[2, 1, 0], [0, 1, 1]]
out = optimize(a)
assert out.ratio == F(5, 3)
assert certify(a, out.potential, out.flows) == out.ratio
```

Here the first pool links 0 with 1 and the second links 1 with 2. Even the best admissible selector cannot get the asymptotic variance below 5/3 of the independent variance per reading. A selector attaining the limit sends one unit each way across each link. In pool zero, starting at state zero, it moves to 1 with probability 1/2.

## Construct and use the table

* Row z, column i is the **joint stationary mass** of generating pool z while in state i. Multiply the stationary mass of i by the probability of generating z from i. All entries share a common unit. Keep the relative weights of different rows. Column totals must reproduce the intended target up to a common scale. Verify that separately.
* Use 2 to 8 states, nonnegative Python integers or Fractions, no empty pools and a connected graph of states sharing pools. Enumerating subsets uses space proportional to the number of pools times 2^(states − 1). Exact arithmetic can be expensive with unrelated denominators.
* At each step draw a fresh pool conditional on the current state. All states with positive mass in that row must be selectable from each other. For i ≠ j use `out.flows[z].get((min(i,j), max(i,j)), 0) / a[z][i]` as the probability of moving from i to j. Stay with the remaining probability. Never divide by an unreachable entry.
* Each edge is stored once, in input units **per direction**. Pass the original table and the proposed potential and flows to `certify` to recompute the factor without searching. The checker raises `ValueError` for invalid budgets or failed equality tests. Compare its return value with any separately recorded claim. A rejected certificate alone says nothing about feasibility of the requested target.

The objective is the limiting variance of the sample mean times sample size divided by the stationary variance. This covers stationary irreducible finite chains including a periodic optimum. A zero factor can arise from alternation. It says nothing about finite-time convergence from a chosen start. The limit is specific to this reading, to time-homogeneous selection from the current state and pool, and to **detailed balance within each pool**. A method balancing only the aggregate transitions, retaining additional history or using discarded values in the estimator needs another analysis.

## Why preserving the rows matters

Both `[[2, 2]]` and `[[1, 1], [1, 0], [0, 1]]` have the same target and possible moves. The optimal factors are respectively 0 and 1. The second table offers a switch only half the time. Merging rows with disjoint opportunities grants a move that the generator did not supply.

## What the certificate proves

Write m for the column totals, M for their sum, W for the states other than 0, w for their total mass and p₀ = m₀/M. Each pool contributes symmetric edge flows with incident sums bounded by its entries. Let L be their aggregate unnormalized graph Laplacian. Ground h at zero. For b with bᵢ = p₀mᵢ on W and b₀ = −p₀w, the variance factor is

    2 bᵀL⁺b / (p₀ w) − 1.

This follows by solving the centered Poisson equation on the finite chain. For any fixed nonconstant h, Cauchy–Schwarz bounds bᵀL⁺b from below by (bᵀh)² divided by the largest possible hᵀLh. Within each pool, sort masses by h and pair opposite quantiles. This maximizes squared differences by rearrangement and is symmetric. The checker independently integrates overlaps of the reflected intervals and verifies both attainment of the resulting energy and Lh proportional to b with positive scale. Each state in W must have an edge to a lower potential, proving connectivity. The returned potential solves Lh = b. Positive rescalings also certify the optimum.

## How the optimizer finds it

Represent h/p₀ by positive increments on nested nonempty subsets of W. For S contained in T the cross term of their two indicators is the total flow from S to the complement of T. Its maximum is

    C(S,T) = sum over z of min(a_z(S), a_z(complement of T)).

Extend symmetrically. Each ordering refining the nested sets realizes all these maxima at once by pairing opposite ends. C restricted to a chain is therefore a positive semidefinite Gram matrix.

Start with W. Solve C d = m on the current chain, using subset sums for m. For every set S comparable to all active sets compute r(S) = sum over T of C(S,T)d(T). Insert a most violated set when r(S) < m(S). Move toward the new stationary point until an increment reaches zero, dropping zero increments and resolving as necessary. An independent insertion has positive entering increment by the Schur complement. For a dependent insertion move along the null vector with entering coordinate one. The violation gives strict descent and the positive diagonal and nonnegative entries force a blocking coordinate. Each insertion decreases dᵀCd − 2mᵀd after correction, so the search cannot revisit a stationary chain. At termination W is tight and active, since otherwise the largest active set U would give r(W) ≤ r(U) = m(U) < m(W).

Ties can require a mixture of orders. For any feasible flows the vector x = L(h/p₀) on W satisfies x(S) ≤ r(S) for compatible S. At termination the desired m also satisfies these inequalities. Sort states by decreasing number of tight sets containing them. This preserves all active levels. Opposite pairing saturates every prefix, so maximizes the sum of x over tight sets by telescoping. The target meets those upper bounds simultaneously, hence this order preserves each tight equality. Subtract as much of this order as possible while keeping the residual feasible under the scaled inequalities. Each partial step adds a tight constraint. If all remaining weight can be taken, prefix bounds for each single state within its level and equality on complete levels force componentwise agreement. Combining the resulting flows gives the claimed equality.

## Count useful readings

With k new proposals per pool, multiply the variance factor by k to compare against serial independent Metropolis–Hastings retaining **every** step, assuming equal proposal costs and free readings. Include actual selection, readout and parallel costs before making a timing claim. Neither method wins universally. With binary target and proposal both fair and k = 3, the pooled factor is 3/5, so serial wins at equal work. Changing those probabilities to 3/100 and 1/100 reverses the decision.

```python
from math import comb
def binary(p, q, k):
    # j counts ones in the pool including the incumbent.
    pmf = [comb(k, j) * q**j * (1-q)**(k-j) for j in range(k+1)]
    return [[(1-p)*a, p*b] for a, b in zip(pmf+[0], [0]+pmf)]

for p, q in [(F(1, 2), F(1, 2)), (F(3, 100), F(1, 100))]:
    serial = 2*p/q - 1  # here p >= q
    print(3 * optimize(binary(p, q, 3)).ratio / serial)
```

The two costs relative to serial are 9/5 and 90897/148505. These are analytic finite models with independent proposals sampled with replacement.

## Related work

[Xi and Wang](https://arxiv.org/abs/2611.15668) develop variational certificates for discrete samplers. Here each candidate pool has a separate budget. [Neal](https://arxiv.org/abs/2403.18054) studies reducing self transitions. [Yang and Liu](https://arxiv.org/abs/2111.15084) compare independent multiple-try sampling with sequential proposals, and [Pozza and Zanella](https://arxiv.org/abs/2410.23174) bound multiproposal performance. This guide optimizes one stationary variance for a fixed joint table. It makes no priority claim.
