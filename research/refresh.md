# When a Gibbs label forgets and remembers

Suppose you plan to keep every other label from a simulation. Checking the correlation two draws apart can miss dependence four draws apart. The checker answers two questions. Is the second label independent of the initial one? Does the third label still pass? A pass at three has a stronger implication under the assumptions below.

## Inputs and outputs

Use two strictly positive finite laws $a,b$ on the same ordered coordinates. For each label supply the **stationary flow** $F_{ij}=a_i K_A(i,j)$ or $G_{ij}=b_i K_B(i,j)$. Each table must be symmetric, nonnegative and sum to one. Row sums recover the law. Supply integers or fractions. A row-stochastic transition matrix on two or more states fails the normalization check.

Start with coordinates drawn at equilibrium given the initial label. At prior $0<p<1$ for B, redraw the label at the current coordinate with its exact posterior probability. Move the coordinate with the selected label's kernel, then repeat. The two conditional kernels must stay fixed across draws and priors. The routine has no way to check these experimental conditions.

~~~python
from fractions import Fraction as Q
from rattle_evolve.refresh import audit

a = [[Q(x, 32) for x in row] for row in ((3, 2, 7), (2, 1, 1), (7, 1, 8))]
b = [[a[i][j] for j in (1, 0, 2)] for i in (1, 0, 2)]
report = audit(a, b, Q(1, 4))
assert report.correlations == (Q(1, 10), 0, Q(1, 1200))
assert report.two_failure is None
assert report.three_failure is not None
~~~

The three values are stationary correlations of the binary label at lags 1, 2 and 3 at the requested prior. At correlation $r$, the final B probabilities from A and B are $p-pr$ and $p+(1-p)r$. Thus zero gives pairwise independence at that lag. Each failure field returns a counterexample prior or **None** for an identity on the entire open interval. Testing just the midpoint gives zero for both later correlations in this example.

## Why finite arithmetic suffices

Write $m=(1-p)a+pb$, $u_i=(b_i-a_i)/m_i$ and $T_{ij}=((1-p)F_{ij}+pG_{ij})/m_i$. The posterior minus $p$ is $p(1-p)u_i$. The coordinates under the stationary mixture evolve with transition $T$, reversible with respect to $m$. Conditioning the initial and the last labels on their adjacent coordinates gives the lag-$n$ correlation

$$
p(1-p)\langle u,T^{n-1}u\rangle_m .
$$

At lag three the inner product equals the squared norm of $Tu$. Hence passing at three implies $Tu=0$. Given **any** coordinate just before the first redraw, the second redraw then has probability $p$ of B. With fresh transition randomness this implies joint independence for labels observed at fixed gaps of at least two, by conditioning successively on the past. It gives no such conclusion for full coordinates or data-dependent observation times.

Let $r$ count distinct ratios $b_i/a_i$ different from one. For $r=0$ all correlations vanish. Otherwise let $D(p)$ be the product of the $r$ distinct linear factors $1+p(b_i/a_i-1)$. Multiplying the lag-two inner product by $D^2$ yields a polynomial of degree at most $2r-1$. Each entry of $Tu$ multiplied by $m_iD$ has degree at most $r$. All these factors are positive inside the interval. Thus checking $2r$ distinct exact priors proves or refutes each identity. The third test uses the individual vanishing squares. Cost is $O(rN^2)$ rational operations for $N$ states. Large tables and large denominators can be expensive.

## Can any reversible kernels pass the third test for all priors?

Exactly when the coordinate set where $a_i=b_i$ has mass at least one half. This is an existence test. To check a particular pair of flows, use the function above.

Group coordinates with identical ratio $s=b_j/a_j$. Denote row $i$ flows into this group by $F_i(s),G_i(s)$. If $Tu=0$ identically, each row satisfies

$$
\sum_{s\ne1}\frac{((1-p)F_i(s)+pG_i(s))(s-1)}{1+p(s-1)}=0 .
$$

Clearing denominators and evaluating at each distinct root gives $G_i(s)=sF_i(s)$, then $\sum_{s\ne1}(s-1)F_i(s)=0$. Between two distinct nonunit groups the total flows must be zero by symmetry, since the multiplier would have to equal both ratios. On any nonunit row the remaining equation also excludes flow to its own group. All nonunit mass must therefore move into the equal-mass set. Symmetry forces that set to have at least half the mass.

Conversely, from every nonunit row move into that set in proportion to its common masses. Complete both flows symmetrically and put leftover mass on the diagonal. Capacity holds by the half-mass condition. The row equations hold because the two laws have equal total mass outside the set.

For a stronger warning about subsampling, divide the following tables by 16. The first two states have different masses between labels. All flow out of those states goes to states with equal masses.

~~~python
a = [[0,0,2,0], [0,0,0,2], [2,0,1,1], [0,2,1,5]]
b = [[0,0,3,0], [0,0,0,1], [3,0,0,1], [0,1,1,6]]
~~~

Lag two passes for every prior, since $u$ is zero on the last two states. At $p=1/2$ direct propagation gives lag-four correlation $7/8192$. Even the equal-mass capacity test passes, but these particular kernels fail at lag three. The tests include direct propagation from both initial laws.

## Why checking all pairwise correlations can still fail

Here are two other flows, each scaled by 12. Use equal prior weights.

$$
12F=\begin{pmatrix}0&0&1&0\\0&0&0&3\\1&0&2&1\\0&3&1&0\end{pmatrix},
\qquad
12G=\begin{pmatrix}0&0&3&0\\0&0&0&1\\3&0&0&1\\0&1&1&2\end{pmatrix}.
$$

Then $u=(1,-1,0,0)$, $Tu=(0,0,1/2,-1/2)$ and $T^2u=u/2$. At every positive even lag the correlation is zero because $u$ and $Tu$ have disjoint supports. Any two retained labels are independent. Direct propagation even gives probability $1/8$ for every three consecutive retained labels. Yet four consecutive retained A labels have probability $255/4096$ instead of $256/4096$. Thus a fourth symbol can be necessary in the four-state test below.

## Is every other label jointly independent?

Lag three gives a sufficient condition, yet a process can fail it and still give independent labels at every other draw. Use this exact test on **small** models. The first two lines below convert the earlier four-state Python tables with total mass 16.

~~~python
a = [[Q(x,16) for x in row] for row in a]
b = [[Q(x,16) for x in row] for row in b]
from rattle_evolve.refresh import stride_two

bad = stride_two(a, b, Q(1, 2))
assert len(bad.word) == 3 and bad.actual != bad.expected
assert stride_two(a, b) is not None  # find a failure anywhere in (0,1)

c = [[Q(x,256) for x in row] for row in ((36,36,24), (36,36,24), (24,24,16))]
d = [[Q(x,256) for x in row] for row in ((45,36,39), (36,27,9), (39,9,16))]
assert audit(c, d, Q(1,2)).three_failure is not None
assert stride_two(c, d) is None  # every finite word factors for every prior
~~~

The observed sequence begins in stationarity. For a word of length $k$ divide its probability by the product of the individual label probabilities. Start a row at $m$. For each letter multiply by $\mathrm{diag}(m)^{-1}F$ or $\mathrm{diag}(m)^{-1}G$ and then by $T$ to skip one draw. The sum of this row gives the ratio. A counterexample reports the prior, word, true probability and independent product.

At fixed prior, only extend rows independent of previously extended ones, preserving the original rows for reporting. If every such extension preserves mass, linearity gives this property on the entire reachable span. Each extension increases the basis size by one when a new independent prefix is processed. There are at most $N$ basis rows including the empty word, so a failure has a witness of length at most $N$. This adapts the linear algebra of [probabilistic automaton equivalence](https://epubs.siam.org/doi/abs/10.1137/0221017).

For any given short word, clear the denominator $D^{2k}$ of its ratio minus one. The initial row contributes degree at most one. Each normalized observed move contributes at most $r$ and each skipped move at most $r+1$. Thus $2+N(2r+1)$ exact interior priors suffice for all words, even if the bases differ at each prior. The fixed-prior algorithm takes $O(N^3)$ rational operations. Testing all priors costs up to $O((1+Nr)N^3)$, with potentially large integers. Use a specified prior if that is the only question.

The projection approach is related to [Liu, Wong and Kong on Gibbs covariance](https://academic.oup.com/biomet/article-abstract/81/1/27/252043) and [Hobert, Roy and Robert on auxiliary transitions](https://arxiv.org/abs/0911.4546). The finite identity check concerns a specific update order and exact equilibrium laws. It cannot certify an empirical histogram, a physical implementation or a speedup.
