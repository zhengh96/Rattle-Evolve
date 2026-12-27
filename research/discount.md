# Which costs should get the same proportional reduction?

A research team can reduce a limited number of nonnegative costs by a common factor. It may then choose how much each item contributes, but it cannot put too much weight on a few items. Can it meet a given weighted mean target? Even with complete freedom to set those weights, reducing the cheapest items first can fail.

## Try a synthetic case

```python
from fractions import Fraction as Q
from rattle_evolve.discount import select

plan = select([0, 4, 6], budget=1, discount=Q(1, 2),
              minimum_count=3, limit=Q(7, 3))
assert plan.chosen == (2,)
assert plan.weights == (Q(1, 3),) * 3
```

Here the count forces uniform weights. Reducing 6 to 3 works. Reducing 4 to 2 leaves the mean at 8/3. The function returns the first feasible window in ascending cost order. Its weights and original indices witness feasibility. It does not minimize the mean among feasible windows. A return of `None` excludes all choices under the assumptions below. Unsupported inputs raise an exception.

## Model and scope

Take n nonnegative costs r, a factor 0 < q ≤ 1 and an integer budget b between 0 and n. Choose b indices and multiply their costs by q to get c. This covers a budget of at most b because additional reductions cannot hurt. Then choose nonnegative weights y summing to one with ∑ yᵢ² ≤ 1/k, where 1 ≤ k ≤ n. This inverse concentration measure does not count independent samples. The tool checks whether cᵀy ≤ L for an exact rational limit L.

Unequal discounts, groups that must move together, prescribed weights and restrictions on which entries may be selected require new analysis. Removing constraints can justify a negative screen only if the relaxed feasible set contains every case of interest. A positive screen need not be implementable.

## Fixed costs

The continuous subproblem is a linear objective on a probability simplex with a squared-distance constraint about its uniform center. See [Duchi and Namkoong, Appendix H](https://jmlr.org/papers/volume20/17-750/17-750.pdf) for the related robust expectation problem. Our discrete step also chooses which entries change.

For h = c − L, test the minimum of F(s) = ∑ (1 − s hᵢ)₊² over s ≥ 0, where the subscript denotes the positive part. Feasibility implies F(s) ≥ k by Cauchy–Schwarz. If ∑ hᵢ ≤ 0 use uniform weights. If all hᵢ ≥ 0, only zero entries can carry mass, so at least k zeros are needed.

Otherwise F decreases initially and eventually increases. At its minimum, zᵢ = (1 − s hᵢ)₊ satisfies hᵀz = 0 and ∑ zᵢ = ∑ zᵢ² = F(s). Thus y = z/F(s) works precisely when F(s) ≥ k. For the active prefix in increasing h, let A and B be its sum and sum of squares. The required s is A/B. Scan until A > 0 and the next h satisfies h A ≥ B, or use the entire list. Each included positive h passed h A < B before addition. The same inequality still holds for it immediately after addition, and it is then the largest included entry. This gives an exact rational witness.

## Why a consecutive window suffices

**Claim.** Write β = floor(k) + 1 − k and γ = (1 − q)/(1 + q). If β ≥ γ, some optimal set of b reductions is consecutive in sorted order. In particular this covers every integer count. Finding feasibility takes at most n − b + 1 fixed-cost checks after sorting, each O(n log n) arithmetic operations. The bit cost of rational arithmetic can matter.

The cases b = 0, b = n and q = 1 are immediate. With k = 1 reduce a smallest entry if possible. With k = n reduce the largest b. For the proof suppose 1 < k < n, 0 < q < 1 and all original and reduced costs are distinct across indices. Perturbation and continuity remove this last restriction. There are only finitely many choices, and a perturbation of size ε in the maximum norm changes each optimum by at most ε. Use a fixed order to break ties.

For a fixed choice S define

    Φ(S) = min cᵀy
    G_S(u;v) = ∑ (u − cᵢ)₊² − k(u − v)².

At v = Φ(S), G_S(u;v) ≥ 0 for u ≥ v by Cauchy–Schwarz. There is a contact point t > v with G_S(t;v) = G'_S(t;v) = 0. To see this, put zᵢ = (t − cᵢ)₊. The continuous ratio (∑ zᵢ)²/∑ zᵢ² starts at 1 just above the smallest cost and tends to n. At ratio k, y = z/∑ zᵢ attains t − ‖z‖₂/√k, a lower bound on every feasible cost. This gives the two equalities. The active zᵢ are unequal, so their number is strictly larger than k. For all u ≥ t the piecewise quadratic G_S has second derivative at least 2β away from knots and a continuous first derivative. Consequently G_S(u;v) ≥ β(u − t)² there.

Fix an optimal S with shortest rank span. If it has a hole, write x < y < z for the costs at its two selected extremes and one unselected interior position. In the rest of this proof y is this scalar cost. Keep v fixed at the old optimum even after changing S. Define

    D_a(u) = (u − qa)₊² − (u − a)₊².

At a fixed u ≥ 0 this gain increases up to a = u/(1+q) and then decreases weakly. Its maximum is γu². For a ≤ u it equals γu² − γ(u − (1+q)a)². Put h = (1+q)y.

**Case t ≤ h.** Replace z by y. For v ≤ u ≤ h we have D_y(u) ≥ D_z(u). For u ≥ h the loss D_z(u) − D_y(u) is at most γ(u − h)², covered by β(u − t)². The new G stays nonnegative everywhere on u ≥ v. A worse optimum would give a negative value there at its own contact point.

**Case t > h.** Replace x by y. For u ≥ h the gain cannot decrease. Suppose the new optimum were larger than v. Its contact point s would satisfy v < s < h and the new G evaluated with the old v would be negative at s. On [s,t] use the curvature of the **new** G, since its active count at s already exceeds k. With d = y − x > 0,

    G_new(t;v) = (1−q)d[2t − (1+q)(x+y)] ≥ (1−q²)d²
    G'_new(t;v) = 2(1−q)d
    G_new(s;v) ≥ G_new(t;v) − G'_new(t;v)²/(4β) ≥ 0.

The contradiction uses β ≥ γ. Either exchange gives an optimum with shorter rank span. Therefore the shortest span has no hole. The argument does not exchange discrete selection with continuous dual maximization.

## A failure outside the guarantee

Take costs (18, 20, 22), budget 2, factor 1/2, k = 1250/451 and L = 299/25. The two extremes give costs (9, 20, 11) and weights (21, 10, 19)/50. They meet both bounds exactly. For the two consecutive choices (9, 10, 22) and (18, 10, 11), evaluate G at 34 and 26 respectively. Both give −607/451. The function raises a ValueError for this unsupported count.

This result concerns a finite allocation model. It gives no evidence on how frequently an inherited method helps, or how to choose discount factors for a physical experiment.
