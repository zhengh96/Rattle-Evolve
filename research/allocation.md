# Can one measurement per row give a positive unbiased total?

Use this if the next measurement has to stay positive, for example before taking a logarithm. Fit once on a complete historical or predicted table. Then draw **one index independently and uniformly in each row**, and observe just those values on the new table. The fitted weights depend on the chosen indices. This makes it possible for a second row to offset variability in the first.

The minimum variance is a property of the table you fit. Even a perfect fit can perform worse than ordinary expansion on the next table. The program estimates the **linear sum**. It makes no claim of unbiasedness after taking a logarithm.

## Try it

From an installation run `python -I -m rattle_evolve --check allocation`. The module uses only the Python standard library. This synthetic example enumerates both possible draws.

~~~python
from rattle_evolve.allocation import fit

plan = fit([[1, 3], [2]])
print(plan.variance)                       # 0
print(plan.estimate([0, 0], [1, 2]))       # 6
print(plan.estimate([1, 0], [3, 2]))       # 6

# Keep the rule but change every response to one.
print(plan.estimate([0, 0], [1, 1]))       # 4
print(plan.estimate([1, 0], [1, 1]))       # 2
~~~

The new total is three. The estimate still averages three but has variance one. Multiplying every observation by its row length gives three on both draws, with zero variance. Use that simpler estimator to roll back. Include the cost of obtaining the calibration table when deciding whether to use this method.

## Interface and assumptions

* `fit(history)` takes nonempty rows with one to four strictly positive entries each. Use Python integers or fractions.Fraction. The returned plan contains information from the calibration table. Keep a sensitive plan private.
* `plan.weights(indices)` returns one nonnegative coefficient per row, in input order. Supply one zero-based integer index per row. Inspecting these weights requires no newly measured values. Avoid using them to change the prescribed draw.
* `plan.estimate(indices, observed)` applies these weights to strictly positive rational measurements. The output is strictly positive, even though a coefficient may be zero. Use the same row and column identities in training and measurement.
* `plan.variance` is the exact minimum variance **on the input table** among estimators that use only the sampled indices and responses, are nonnegative, and are unbiased for the sum on every positive table, with the same sampling law and fixed auxiliary information. `plan.list_count` measures stored priority lists.
* Do not use the guarantee with dependent or adaptive draws, missing responses, unequal probabilities within a row, or rules fitted after inspecting the new outcomes. If new responses are random, the finite table analysis is conditional on potential outcomes fixed independently of selection. It does not quantify that additional source of uncertainty.

## Why the optimum is attainable

Write D for the product of the row widths. Each draw tuple has probability 1/D. For a set S of cells, let m(S) be its calibration mass and h(S) the number of tuples hitting at least one member. Replacing all entries in S by an arbitrarily small positive number leaves observations on misses unchanged. Unbiasedness on the modified table and nonnegativity bound the expected contribution on misses by the total mass outside S in the limit. Therefore every eligible estimate T satisfies, for c ≥ 0,

    E[max(T − c, 0)] ≥ max over S of {m(S) − c h(S)/D}.

Twice the integral from zero to infinity is a lower bound on the second moment. Independent auxiliary randomness does not evade this argument.

Select a nonempty group maximizing m(S)/h(S), assign its hitting tuples the level D m(S)/h(S), and remove the group and those tuples. Repeat, counting hits among the remaining tuples with the original denominator D. Comparing a maximizing group with its union with any remaining set shows that the next density cannot increase. Every positive remaining mass retains at least one hit. This gives each tuple a strictly positive level. For any c, the union of the groups above c attains the displayed bound if we can implement these levels. The program reports the variance of this distribution.

## How to implement a level without listing the tuples

Within such a group, let y be the demands of the cells and L the level divided by D. For every subset S, y(S) ≤ L h(S), with equality for the group. We distribute L per tuple hitting this group among its visible cells. The demand of each cell must be paid in full over the tuples.

1. Order the cells by decreasing demand, breaking ties by input order. Let vᵢ count the tuples on which i comes first. They hit i and miss all earlier cells and previously removed groups. Thus v(S) ≤ h(S), with equality for the group.
2. Give L−u to the first selected cell in this list. Find the least residual capacity u in [0,L] for which the remaining demands obey all subset inequalities. To compute it start at zero. Find a subset maximizing

       y(S) − (L−u)v(S) − u h(S).

   If this is positive, increase u by that excess divided by h(S)−v(S). The denominator must be positive by the original inequalities. Each such step makes a violated constraint tight. It never skips the least feasible u. There are only finitely many such ratios.
3. If u is zero, all demands are filled. Otherwise the last violated subset is now tight, nonempty and proper. The remaining demands are nonnegative by the inequalities on complements. Give the tight subset all the residual capacity on its hits. The other cells get only the tuples missing that subset. Their inequalities follow by adjoining the tight subset and subtracting its equality. Recurse on the two smaller groups, even if the current list received zero. Zero-capacity branches contribute nothing.

For each weighted list, the plan records the cells to avoid and the priority order. If a cell receives amount a on the observed tuple, it contributes D a times its new response divided by its calibration value. The amounts summed across all tuples equal its calibration value, so its expected coefficient is one. On the calibration table the contributions sum to the assigned level. This proves both unbiasedness on future tables and attainment of the pointwise lower bound. Equality at every threshold proves optimality even against nonlinear rules.

For fixed numbers of selected cells in each row, the largest signed mass uses the highest scoring cells in that row. The search keeps just the best mass for each attainable product of remaining widths. With n rows of width at most four, a nonzero product has form 2ᵃ3ᵇ with a ≤ 2n and b ≤ n. At most 2m−1 lists are stored for m cells, by binary splitting. Large rational denominators and repeated subset searches can still make fitting expensive.

## When historical perfection forces a loss

Sometimes even choosing a different optimum cannot help. Take two rows [6, 1, 1, 1] and [3, 3, 3, 3]. The optimum outputs 24 when the first cell of the first row is drawn and 20 otherwise. The contribution of that cell alone uses all the mass available on those hits. Every optimal nonnegative **linear** rule must give the second row zero weight there.

Now keep the first row and make the second [100, 1, 1, 1]. The entry 100 can receive positive weight on at most 3/16 of the draws. For an entry t in a table of total M, if only probability p is available to carry it and t > pM, conditioning gives variance at least (t−pM)²/[p(1−p)]. Here M=112 and the lower bound is 1597696/39, above the ordinary variance 29478. This argument depends on weights fixed as functions of indices and the old table. It does not rule out changing the design or using more observations.

## Verification and sources

The synthetic tests enumerate all outcomes and all subsets on small instances, integrate the bound independently, and check every expected coefficient. They also exercise a large implicit support. [Cohen and Kaplan](https://arxiv.org/abs/1109.1325) distinguish partial observations from all-or-nothing sampling. [Cohen](https://arxiv.org/abs/1212.0243) discusses pointwise comparators for monotone sampling. The allocation problem is closely related to implementing a reduced form with priority orders in [Cai, Daskalakis and Weinberg, Theorem 6](https://arxiv.org/abs/1112.4572v2). The program uses a finite count search and splits tight sets directly. The existence of related results precludes a priority claim for the general principle.

Report the calibration and held-out variances separately when [returning a correction](transfer.md). A successful fit alone does not demonstrate transfer.
