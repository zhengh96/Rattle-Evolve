# Can a step that keeps its observations switch often enough?

A simulation has two equally probable signs at stationarity. Changing the sign keeps a set of observed scores fixed. The scores need not tell us everything about the simulated state. If their distributions differ by sign, a shortage of probability mass on one side limits how often the step can switch.

Use this check to rule out a proposed rate **before** paying for a transition implementation. It applies to a single stationary step. It does not bound a strategy that can change the scores during the switch.

## Start from the sampling record

For each of two types of observation, define events from smallest to largest by inclusion. For example, decrease a score threshold from high to low. A row `(a, b)` certifies that the probability of the event is at least a/D under the positive sign and at most b/D under the negative sign. Include the empty event and the sure event. Both columns must be nondecreasing integers from zero to D. Do not substitute raw counts for probability guarantees. If the bounds are statistical, they must hold simultaneously over all events used in both tables.

Each type has k copies with identical marginals given the sign. All four results are intervals for the **largest possible stationary switch probability** compatible with the bounds and the specified dependence assumptions. A lower endpoint does not guarantee that an actual algorithm will switch.

~~~python
from fractions import Fraction as Q
from rattle_evolve.retained import regimes

a = [(0, 0), (2, 1), (4, 4)]
b = [(0, 0), (3, 2), (4, 4)]
rates = regimes(a, b, k=3, D=4)
want = Q(5, 8)
assert rates["iid_pairs"][1] < want
assert rates["columns"][0] > want
~~~

| Key | What is known conditional on the sign | Exact ceiling here |
|---|---|---:|
| independent | All 2k copies are independent | 69/128 |
| iid_pairs | The k pairs are independent and identically distributed. The two entries in each pair can depend on each other. | 39/64 |
| columns | Each column is a sequence of independent copies. Dependence between the two columns can involve any indices. | 21/32 |
| marginals | No independence information | 3/4 |

If the record proves only the column condition, a rate of 5/8 remains possible. Assuming independent pairs would rule it out. Choose a row whose assumptions the generator actually guarantees. Reject a requested minimum only when the upper endpoint is **strictly below** it. Otherwise keep the decision open. Increase `cells` for finer arithmetic if needed. The routine uses integer arithmetic and exact fractions. Memory grows with the number of retained bins and the number of input points.

## Why the ceilings are sharp

Write P and Q for the conditional laws of the retained scores. At any score, flow from positive to negative is bounded by both outgoing and incoming stationary mass. The reverse direction has the same constraint. Total switches in both directions therefore have probability at most the overlap, the sum of min(P,Q) over scores. Assigning half of that minimum to each direction and leaving the rest in place attains the bound. This construction need not mix the full state space.

Plot each event as (b/D, a/D). The upper concave envelope of these points and the endpoints defines an experiment. A segment's horizontal increment is its Q mass and its vertical increment is its P mass. Split segments at intermediate event abscissas to satisfy every row. Assign any initial vertical mass to the first nonempty bin that needs it. Such splitting leaves likelihood ratios unchanged. Zero probability bins are allowed.

For any rate t ≥ 0 the maximum of P(E) − t Q(E) over tests E is at least the largest (a − t b)/D in the input. The envelope experiment attains all these minima at once by taking the segments of slope greater than t. Fixing the rest of an independent product at masses u, v, the contribution of one experiment to overlap equals u minus the maximum of u P(E) − v Q(E). Replacing that experiment by its envelope thus maximizes overlap, including when u or v is zero.

For dependent pairs take the upper envelope of the **union** of both sets of points. Any joint observation can be projected to its two entries and must be at least this informative. Conversely the binary [Blackwell order, Proposition 16](https://arxiv.org/abs/1401.3146) lets us generate each marginal by randomizing the common envelope's output. Draw those randomizations independently given that output. The resulting pair and the common envelope dominate each other. Repeat the pair k times for `iid_pairs`.

For `columns` do the repetition first. At equal weights the common envelope has the smaller of the two column overlaps. For `marginals` this same argument applies to one copy, which can then be duplicated k times. These are attainable statements about unrestricted compatible laws. Extra support or dynamical restrictions can reduce what is physically possible.

## Numerical check

Keep integer mass pairs (p,q) with common denominator Z. Singular terms never contribute to overlap in a product. When the table grows, group by the integer part of cells × p/(p+q). Summing both masses within a group cannot decrease overlap. For arbitrary continuation weights r,s, the increase after grouping is zero unless the sign of rp − sq changes within the group. There is at most one such group because the bins are ordered.

For a group with totals A,B the increase divided by r+s is maximized when rA = sB. To see this, set r+s to one. The increase is piecewise convex on either side of that crossing and vanishes at both endpoints. Its peak is the sum of |pB − qA| divided by 2(A+B). The remaining product's two laws have combined mass two. Taking the largest group peak times two, rounding up in integer mass units and dividing by Z bounds the error at this step. Add these bounds over steps. Finally intersect with the ordering of the four model classes. This gives an enclosure even when a coarse grid cannot settle the question.

For background on discretizing binary experiments in a different application, see [Doroshenko et al., sections 2 and 5](https://doi.org/10.56553/popets-2022-0122). The certificate here uses posterior bins and direct integer bounds. Run `python -m rattle_evolve --check retained` for the synthetic example.
