# Will every requested label appear?

Suppose a schedule produces one label at each draw. You know the marginal
distribution at each draw and need at least one occurrence of each requested
label. The smallest and largest possible probabilities can be very different.

```python
from fractions import Fraction as F
from rattle_evolve.coverage import bounds, verify

p = [[F(x, 10) for x in row] for row in [(4, 4, 2), (1, 1, 8), (1, 1, 8)]]
b = bounds(p)
print(b.lower, b.upper, b.labels, b.rows)  # 0 2/5 (0, 1) (0,)
print(verify(p, b))                       # True
print(bounds(p, required=[2]).lower)      # 4/5
```

Each of the first two labels has expected count 3/5. At most one can be
observed at the first draw. Their combined expected count after that draw
is only 2/5. Any promise of at least 50% complete coverage is impossible.
Moving the first two rows to (4,1,5) and (1,4,5) in tenths preserves all
column totals but raises the maximum to 3/5. Neither schedule guarantees
any positive chance of complete coverage under arbitrary dependence.

Use nonempty lists or tuples with exact int or Fraction entries. Each row
must sum to one. Keep the same column order, even for optional labels.
Specify a nonempty list or tuple of distinct zero-based indices or omit
`required` to request every label. The cut uses original row and column
indices. The flow has one row per draw and one column per requested label
in increasing index order. Pass the same request to `verify`. Verification
checks both endpoints with sums and comparisons, without optimizing.

## When to decline

Use marginals under a single common law. For example, a fair first draw
followed by a copy of that draw has two uniform marginals. Reading the
transition after observing label zero would instead supply a point mass
for row two. A single history cannot generally supply the other branches.
Even with the correct uniform marginals, a copy and a flip give complete
coverage probabilities zero and one. If transition rules constrain the law,
the interval stays valid but its endpoints can become unattainable.
Estimated probabilities need separate sampling error analysis. Keep the
original records if you need to change the law, audit missing draws or
reconstruct a particular trajectory.

## Why both bounds are sharp

Write p[t,i] for the probabilities. The chance of missing label i is at most
c[i] = 1 − max_t p[t,i]. A union bound gives the lower endpoint
max(0, 1 − sum_i c[i]) over requested labels. Allocate disjoint tags i with
mass at most c[i], using min(1, sum_i c[i]) in total. Give any leftover mass
an unrestricted tag. At each draw, transport tag mass to the prescribed
label probabilities, forbidding tag i from label i. Every single tag has
enough accessible mass. Any two different tags together can reach all labels.
These are all the supply cut conditions, so transport exists. Sample each
draw conditionally on the same tag. Every restricted tag misses its label,
attaining the bound.

For an upper candidate q, connect a source to each requested label with
capacity q, each label i to draw t with capacity p[t,i], and each draw to
a sink with capacity q. Any joint law with coverage q supplies such a flow
by marking a single occurrence of each requested label on successful paths.
On those paths at most one mark can occur per draw.

Conversely, suppose all source edges saturate and q is positive. Fill each
flow row to q using residual row probabilities, including optional columns.
Divide by q. Row sums are one and required column sums are at least one.
This matrix is a mixture of integral schedules covering all required labels.
To see this, perturb fractional edges alternately around a bipartite cycle
in either direction. If acyclic, take a path between leaves of a fractional
component. Only slack columns can be leaves since all tight sums are integers.
Perturb along the path instead. Either way the matrix cannot be a fractional
vertex. Mix the resulting successful schedules with any coupling of the
remaining mass when q is below one. This gives coverage at least q.
The case q = 0 requires no construction.

For source-side labels S and draws R write w for the total mass of S
outside R and d = |S| − |R|. A cut lacks d q − w units of the target flow.
When q = 1 fails, use a minimum cut and reduce q to w/d. A violating cut
always has d positive. At the previous q its deficit was maximal and at
the reduced q it is zero. Any new violation must therefore have strictly
smaller slope d. With k requested labels this takes at most k + 1 flow
solves. The last ratio certifies the upper limit and a saturated flow
certifies attainability. At one the empty cut suffices.

This implementation reuses the breadth-first augmenting paths in
[visits](visits.md). It stores a dense residual matrix with (draws + k + 2)
squared entries. Large tables or large rational denominators may be expensive.
Keep the certificate for repeated checks. The underlying
[minimum cut](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.flow.minimum_cut.html)
can also be computed independently with integer capacities after common scaling.
