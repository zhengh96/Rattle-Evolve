# How much motion is required for a precise count?

A small variance of a label count can coexist with strongly dependent samples. If a real-valued score separates the two labels, we can sometimes disqualify a proposed cost for producing the count. We need a justified motion budget for the score, ordinary reversibility and a few summaries. No trajectory or transition matrix is required by the calculator.

## Check the sampling design first

- Fix the total number of readings $N\ge2$ and the lengths of $B$ nonempty segments before sampling. The calculator only needs $B$. Each segment must come from a stationary, time-homogeneous Markov chain with **ordinary detailed balance**. Include hidden variables when checking this. Different segments may have different kernels. No irreducibility, spectral gap or nonnegative spectrum is needed.
- Each state yields a binary label $L$ and a real score $S$. Their joint marginal must be common to all readings. One fixed $p=\Pr(L=1)$ lies in $[a,1-a]$, with $0<p<1$. Use a guaranteed lower bound $a$ on both label probabilities. For an event, take its indicator as the score.
- Segment counts must have zero or positive total cross-covariance. Independent stationary starts with independent random numbers suffice. Coupled starts, adaptive stopping or post-selection need separate justification. Condition on any pilot before checking these assumptions.
- Let $q=p(1-p)$ and $F=\operatorname{Var}(\sum L)/(Nq)$. Supply an upper bound on this ratio for the **entire** sample. $F=1$ is the independent-count variance. It does not imply independence. A variance lower bound by itself cannot disprove a required success probability.

## What an earlier researcher can save

For each threshold $z$, let $\delta(z)$ be the absolute difference between the two conditional CDFs of $S$ given the label. A useful scalar is

$$
J=\int(\delta(z)-1/2)_+\,dz.
$$

For empirical distributions, sort the unique score values, compute the two CDFs at each left endpoint and sum interval lengths times positive excess. Preserve the score definition, the populations and any uncertainty analysis. An empirical integral alone gives no guarantee for unseen populations. The conditional CDFs must still apply after a change in label proportion. An ordinary Wasserstein distance integrates the entire gap and cannot be substituted for $J$.

Let $D$ be the expected sum of absolute score increments **inside** segments. Disregard jumps between segments. For $0<J<\infty$, use the ratio $D/((N-1)J)$, always normalized by $N-1$, including when there are restarts. Divide an established upper bound on $D$ by a positive lower bound on the denominator to get a conservative cap. If $J$ vanishes, the single-event calculation can still help.

~~~python
from fractions import Fraction as Q
from rattle_evolve.label_path import count_changes, motion_ratio, variance_floor

settings = dict(minimum=Q(1, 4), blocks=4)
assert count_changes(1, 100, variance_upper=1, **settings) > 33
assert motion_ratio(100, variance_upper=1, **settings) > Q(2, 3)
assert variance_floor(Q(1, 2), 100, **settings) > Q(3, 2)
~~~

The three synthetic examples concern different inputs. The first counts **total** expected changes for a perfect distinguishing event. The second gives a lower bound on normalized motion. In the third a motion cap of one half excludes a count variance ratio of 1.5 or less. With ten segments the same cap no longer excludes 1. An unexcluded design may still be impossible. Supply integers or exact fractions. Round input bounds outward.

## Finite-window derivation

For one segment of length $n$, let $P$ be its Markov operator. On stationary $L^2$, this is a self-adjoint contraction. Write $f=L-p$, let $g$ be the centered threshold indicator, and denote the segment's count variance ratio by $F_i$. Summing covariances by lag gives

$$
H_n(x)=\sum_{j=0}^{n-1}(1-j/n)x^j,\qquad
\langle f,H_n(P)f\rangle=q(1+F_i)/2.
$$

The finite-window correction we use is

$$
0<H_n(x),\qquad H_n(x)^{-1}\le [n(1-x)+2]/(n+1),\quad -1\le x\le1 .
$$

Indeed, with $A=\sum_{j=0}^{n-1} x^j$, $(1-x)H_n(x)=1-xA/n$. For negative $x$, $A\ge0$ gives $H_n(x)^{-1}\le 1-x$. For nonnegative $x$, both sequences in the sum for $H_n$ are nonincreasing. Their mean product is at least the product of their means, so $H_n(x)\ge(n+1)A/(2n)$. Hence the inverse is at most $1-x+2x/(n+1)$. Both upper bounds imply the displayed correction.

Let $C_i$ be the stationary one-step crossing probability. The Dirichlet form of $g$ is $C_i/2$. Spectral Cauchy–Schwarz, with $H_n(P)$ and its inverse, yields

$$
q^2\delta^2\le\frac{q(1+F_i)}2
\frac{n C_i/2+2\operatorname{Var}(g)}{n+1}.
$$

Set $w_i=n_i-1/n_i$ and use $\operatorname{Var}(g)\le1/4$. The total expected crossings $M$ satisfy

$$
M\ge4q\delta^2\sum_i\frac{w_i}{1+F_i}-B+\sum_i1/n_i .
$$

This includes singletons. For $B<N$ define $V=N-B^2/N$, $U=N(1-(N-B+1)^{-2})$ and $d=B-B^2/N$. Cauchy–Schwarz gives $\sum_i 1/n_i\ge B^2/N$, so $0<W=\sum w_i\le V$. For example, lengths 1 and 3 give $W=8/3$ and $V=3$. Each length is at most $N-B+1$, so $\sum w_i F_i\le UF$ by the count covariance assumption. Weighted Jensen gives a lower bound $W^2/(W+UF)$ on the sum of fractions. Including the offset gives

$$
M\ge h(W)=4q\delta^2 W^2/(W+UF)+N-B-W.
$$

The derivative $4q\delta^2[1-(UF/(W+UF))^2]-1$ is nonpositive since $4q\delta^2\le1$. Thus $h(W)\ge h(V)$. Using $q\ge a(1-a)$ gives

$$
M\ge(K\delta^2-d)_+,\qquad K=\frac{4a(1-a)V^2}{V+UF}.
$$

Here $F$ may be replaced by its upper bound. For $B=N$ there are no within-segment transitions and the functions return zero.

## From a threshold to a budget

If $K\ge4d$, let $c=K+\sqrt{K(K-4d)}$. The identity

$$
K\delta^2-d-c(\delta-1/2)=K(\delta-c/(2K))^2
$$

shows that $M\ge c(\delta-1/2)_+$. For $K<4d$ use zero. Integrating the crossing indicators over all thresholds gives $D$ by Tonelli's theorem. Thus the normalized motion is at least $c/(N-1)$, rounding the root down. To invert a cap $r$, set $s=(N-1)r$. A necessary condition is $K\le 4d$ when $s\le4d$ or $K\le s^2/(2(s-2d))$ otherwise. Solve for $F$, truncating below at zero. This is a one-sided certificate. The envelope for this quadratic does not assert attainability for the chain.

If each extra start costs at least $h$ and the propagation work is at least $D/v$ for a verified $v>0$, add $(B-1)h$ to that work bound. Compare with the budget separately for every permitted $B$. Equality is insufficient for rejection. Include the cost of establishing a stationary start. Recovering a stored sample is not proof of a fresh independent start.

## Two failure cases

Take a uniform random location on a cycle of 32 states and a fair fixed direction. Advance one location in that direction each step. Use the same label and score, one on the first half and zero on the other half. A full tour has a constant count and crosses at most twice. Reversing the direction implements time reversal, and both observables are invariant under this flip. The full chain lacks ordinary detailed balance. Applying the bound to this example would be wrong.

For two segments of length 50 let the first label be a fair coin, held fixed. Hold its opposite in the second. Both segment kernels are stationary and reversible and the total count has zero variance. Take the score equal to the label. There are zero within-segment changes. The segment counts are negatively correlated, violating the aggregation condition.

For background see [Sherlock, pp. 7–8 and Appendix A](https://arxiv.org/abs/1809.01903) on variational representations for reversible chains and [Macieszczak](https://arxiv.org/abs/2411.15118) on occupation uncertainty for continuous-time dynamics. The derivation above works directly with finite discrete windows. The example and [tests](../tests/test_count_motion.py) use synthetic inputs.
