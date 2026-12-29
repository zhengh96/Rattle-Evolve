# Is it cheaper to share draws between two estimates?

Two statistics A and B must each use n independent draws from one law.
You want their sum. To study a difference, first negate B and its
covariances with A. Pick the number k of common draws in advance.
The other draws are independent, even if values happen to coincide.
Both statistics must be deterministic and symmetric in their inputs.
A draw can be a whole synchronized block.

One fully shared panel costs one unit. A panel with k shared draws costs
1 + r (1 − k/n), where r is the additional fractional cost of generating
a separate set. The objective is this price times the variance of the
sum. It determines the variance coefficient when averaging independent
panels under a large common budget. Changing k preserves the mean, so
a bias in the estimate persists. Small budgets, startup charges and
nonlinear pricing require separate analysis.

## Try the decision

```python
from fractions import Fraction as Q
from rattle_evolve.shared_blocks import certify

# n, extra price, variance of A, variance of B, covariance with all draws shared
args = (3, Q(1, 2), 1, 1, Q(-1, 3))
assert certify(*args) is None
assert certify(*args, first=(Q(1, 3),)*3) == 3
assert certify(3, 0, 1, 1, 1) == 0
```

The return value n certifies that full sharing minimizes the objective.
Zero certifies separate draws. A certified endpoint tie favors full sharing.
For example, `certify(2, 1, 1, 1, 1)` returns None because both endpoints
cost 4 in variance times price and sharing one draw can attain 3.
None leaves the decision open. A partial policy could win. If so,
retain the correspondence between inputs and outputs, then recompute
the two statistics under the intended sharing rules.

Supply exact integers or fractions. The optional triple contains
n times the variance of E[A | X₁], n times the variance of E[B | X₁],
and n times their covariance, where X₁ is a shared draw. These are
moments of the summed first-order projections. To get them from a
finite uniform law, hold the first input fixed, average over all other
draws with replacement, then take population moments over the first
input. A local derivative need not give these moments. Fitted values
describe a model only. Even exact arithmetic does not establish the
physical independence of observations from one trajectory.

## Why the output pairs can be insufficient

Take three draws. Each supplies four independent fair signs W, Z₁, Z₂,
Z₃. Form U by adding the three W values and dividing by √3. For each
Z channel multiply its three signs, then add the three products and
divide by √3 to form T. U and T are independent with the same law.

Take A = √(2/3) U + T/√3 and B = −√(2/3) U + T/√3. In a second
system exchange U and T in both formulas. Under full sharing, even
the joint output distribution is identical. Both match the first
five arguments above. At price r = 1/2, full sharing costs 36/27 in
variance times price for each system. Sharing two draws gives 35/27
in the first system. The second system has the first-order triple in
the example and full sharing wins. The stored output pairs alone
cannot distinguish these cases.

## Derivation

Use the [Hoeffding decomposition](https://doi.org/10.1214/aoms/1177730196)
into orthogonal terms indexed by subsets of the input coordinates.
Each term has conditional mean zero given any proper subset.
Let Cⱼ denote the covariance between the sums of order-j terms of A
and B under full sharing. Symmetry equates contributions from subsets
of the same size. At overlap k, only terms whose entire index set is
shared can contribute. Therefore

$$
C(k)=\sum_{j=1}^n \frac{\binom{k}{j}}{\binom{n}{j}} C_j,
\qquad \sum_j C_j=c, \qquad \sum_j |C_j|\le\sqrt{ab}.
$$

The last inequality follows by Cauchy–Schwarz. At k < n put t = k/n.
The coefficients range from zero to t. The negative terms have total
magnitude at most (√(ab) − c)/2. Thus a lower bound on the variance is

$$
L(k) = a+b+t(c-\sqrt{ab}).
$$

If first = (x, y, h) is available, fix the order-one terms, apply
the same argument to the remaining orders and use

$$
L(k)=a+b+2th+\frac{k(k-1)}{n(n-1)}
\left(c-h-\sqrt{(a-x)(b-y)}\right).
$$

These bounds are attainable over unrestricted symmetric statistics
with the specified feasible moments. Place the negative residual
covariance at the lowest available order and the positive part at
order n. For example use standardized sums of products of centered
unit-variance signs over all subsets of each chosen size. For residual
variances u, v with product positive and covariance d, use the fraction
(1 − d/√(uv))/2 of each residual variance at the low order with opposite
signs. Use the rest with matching signs. For zero residual product
the residual covariance vanishes. When n = 2 and first is given, k < 2
retains only the known order-one contribution.

On [0, n−1] each bound is concave and nonnegative, as seen at the
endpoints. Multiplication by a positive affine price preserves log
concavity where the bound is positive. A zero endpoint already
attains the minimum. Hence it suffices to check k = 0 and n−1, and
compare against the known full-sharing variance a+b+2c. The code
compares the square root by checking signs before squaring. An
unresolved answer does not establish an improvement for a particular
experiment.

For more general cost allocations with control variates see
[Gorodetsky et al.](https://www.alexgorodetsky.com/static/papers/gorodetsky_et_all_acv_2020.pdf).
The test here fixes both estimators, their counts and marginal laws.
