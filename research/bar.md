# Checking a finite-sample Bennett root

The input is a pair of lists of dimensionless forward and reverse works. The reverse values use the reverse-process convention of [PyMBAR's BAR interface](https://pymbar.readthedocs.io/en/stable/other_estimators.html). With $q=n_F/n_R$ and $g(x,k)=1/(1+k e^x)$, solve

$$R(d)=\sum_{w\in F}g(w-d,q) - \sum_{w\in R}g(w+d,1/q)=0.$$

This is a numerical reference for a given sample. It says nothing about sampling bias, uncertainty, correlations or the physical accuracy of a free energy. Consult [Bennett (1976)](https://doi.org/10.1016/0021-9991%2876%2990078-4) for the estimator.

## Can the remaining works still change a decision?

Fix the final numbers of forward and reverse samples. Keep all observed
values fixed and allow each missing work to be any finite real. For
equal-weight samples the size ratio q in the equation above is the
**final** ratio even when the current counts differ. If the observed
terms at d sum to R and m_F, m_R are still missing, the final signed
sum is enclosed by

$$ [R-m_R, R+m_F]. $$

Every forward term is between zero and one, and each reverse term is
subtracted. The endpoints can be approached with unconstrained works.
The code additionally encloses arithmetic error. A strictly negative
upper bound proves the final root exceeds d. A strictly positive lower
bound proves it lies below d. An interval touching zero is inconclusive.
No probability or independence assumption is needed for this finite
sample question.

```python
from rattle_evolve.bar import prefix_residual

# Synthetic reduced works in process signs. One measurement remains
# in each direction for each experiment.
left = prefix_residual([4]*3, [-4]*3, 1, final=(4, 4))
right = prefix_residual([-4]*3, [4]*3, -1, final=(4, 4))
assert left.upper < 0 and right.lower > 0
```

These two completed roots must differ by more than two reduced units.
Suppose each final report must lie within half a unit of its own root
and the reports must agree within one unit. The triangle inequality
limits the root difference to two. No completion can pass all three
requirements. A separate agreement rule that does not link the reports
to these roots would give no such conclusion.

Use a pair of positive integer counts for `final`. Either observed list
may be empty. Keep repeats. The returned `Residual` has scale zero.
Never add missing counts directly to the scaled result of `residual`.
For two forward works of 10 and two reverse works of 11 at zero, the
scaled lower bound exceeds one, but one more pair can reverse the sign.
The implementation bounds the observed sum multiplied by exp(−scale)
after scaled evaluation and before adding the missing terms.

This test does not justify dropping failed attempts, changing weights,
estimating a mean from selectively completed experiments, or stopping
when complete diagnostics are required. Keep the prefix, final counts,
cuts and reasons for stopping. If precision limits the result, increase
`bits` or continue collecting observations.

## Why a sign can disappear

Take synthetic work values $F=(10-a,10+a)$ and $R=(-10-b,-10+b)$. The identity $g(x,1)+g(-x,1)=1$ gives the exact root 10. For $a=110$, $b=120$, evaluating either sum near the root in ordinary double precision can yield exactly 1 even when the two true sums differ. Directly checking a small floating residual is insufficient.

There is only one root. Each forward term increases strictly with $d$ and each reverse term decreases. For $d$ at or below the smallest entry of $F\cup(-R)$ the forward sum is at most $n_F/(1+q)$, and the reverse sum is at least $n_R q/(1+q)$, the same quantity. The upper bound follows by reversing the inequalities at the largest entry. These inequalities certify the initial interval even with unequal sample counts.

## Arithmetic argument

The core evaluates only rational operations on the supplied data. For negative arguments use $g(-x,k)=1-g(x,1/k)$. Collect the constant, including zero arguments, and identical terms exactly. For $x>0$ write $t=e^{-x}$, so $g(x,k)=t/(k+t)$. If the total coefficient of $t$ at this $x$ vanishes, apply

$$\frac{t}{k+t}=\frac{t}{k}-\frac{t^2}{k(k+t)}.$$

Cancel the first terms before bounding the remainders. For zero constant, multiply the residual by $e^s$ where $s$ is the smallest remaining numerator exponent. For nonzero constant set $s=0$. Every exponential now has nonpositive argument, and the sign is unchanged.

For $x\ge p$ bound $e^{-x}$ by $[0,2^{-p}]$ since $e>2$. Otherwise halve the argument until at most one, enclose the exponential between consecutive odd and even alternating Taylor sums, then square back. Every rounding goes outward on a dyadic grid. All denominator lower bounds are positive. The code bounds each term independently, rounds outward before adding, and reverses endpoints for a negative coefficient. The precision parameter controls work, with no promise that a given sign is resolvable.

Bisection changes an endpoint only with a proved weak sign. When the midpoint sign is unresolved, the two quarter points can still narrow the interval. Failure to prove the requested width returns `None`. The verifier checks the two endpoint signs or the initial bounds directly. It shares the arithmetic implementation with the producer. The independent Decimal tests use the original sums, with a tolerance for a limited range of inputs. They are numerical cross-checks, not formal proofs.

## Returned counterexample

An independent reviewer suggested $F=(x,x,x,x)$ and $R=(x,2x)$ at $d=0$. For $t=e^{-x}$ the residual equals

$$\frac{2t^2(1-t)(1-4t)}{(2+t)(1+2t)(1+2t^2)}.$$

It is positive for $x=10000$. First-order scaling alone at 96 bits enclosed zero. The returned example motivated the exact cancellation step. The new implementation proves the sign at the same precision. Both versions could already enclose the root to the default width. The improvement is a sign decision on an adversarial input. Other cancellations may still require higher precision or abstention.

## Cost and boundaries

This is a small reference oracle for rational samples. Inputs can be integers or `fractions.Fraction`. Use `Fraction.from_float(x)` to audit a stored binary64 word. Use `Fraction("0.1")` for a stated exact decimal. These are different questions. Each probe processes distinct work values with arbitrary precision arithmetic. Long trajectories, unbounded input bit sizes and large precision requests can be expensive. Use explicit resource limits with untrusted inputs. No molecular data or model is required.

## When a path must end in a specified region

A reversible switching experiment may start in a restricted equilibrium region and end outside the conjugate region. Losing the link between terminal flags and recorded work can then change a decision even when both hit counts survive.

Assume partial equilibrium in the specified regions, conjugate paths, correct work and a valid microscopic fluctuation relation. See [Junier et al., Eq. (3) and derivation](https://arxiv.org/abs/0901.3886). The partial-equilibrium relation is prior work. This routine only checks a **finite estimating equation** and what can be certified when labels are missing. It cannot establish those physical assumptions.

Let $N_F,N_R$ count all attempts, $q=N_F/N_R$, and $A_i,B_j$ indicate that the final configuration meets its directional target test. With the work signs above, the restricted score at a proposed dimensionless difference $d$ is

$$S(d) = \sum_i A_i g(w_i-d,q) - \sum_j B_j g(v_j+d,1/q).$$

The reverse-process work $v_j$ has **not** been negated. At positive hit totals in each direction, every completion has a unique root. For known flags, solving ordinary BAR on the successes alone would instead use the hit-count ratio. To translate that root back to this equation, add $\log[(k_R/N_R)/(k_F/N_F)]$, where $k_F,k_R$ are the hit totals. This follows by equating the two exponential prefactors. The routine uses the attempt ratio directly.

### Example with synthetic works

```python
from rattle_evolve.bar import return_residuals

f = [(0, True), (0, True)]
r = [(-4, None), (4, None)]
totals = dict(forward_hits=2, reverse_hits=1)
low, high = return_residuals(f, r, -1, **totals)
assert low.upper < 0 < high.lower  # two assignments give opposite answers

r[0] = (-4, False)  # one recovered terminal record
low, high = return_residuals(f, r, -1, **totals)
assert low.lower > 0  # all remaining roots are below -1
```

Give one (work, status) pair per attempt. True means hit, False means miss, None means a lost association. Supply exact positive hit counts including known hits. Use integers or fractions for work and the trial difference. Never discard failed paths or use this to impute missing work. With exactly one zero-hit direction the score has no finite root. With no hits in either direction it vanishes everywhere and identifies no unique root.

### Why two assignments suffice

Each forward contribution decreases with its own work. Each signed reverse contribution increases. To minimize the score, assign the remaining forward hits to the largest available forward works and reverse hits to the smallest available reverse works. Reverse these choices for the maximum. The assignments are attainable when only the retained flags and totals constrain the links. Additional constraints such as shared path identities may exclude them, in which case the bounds still enclose the scores but the extreme examples may be infeasible.

The two results enclose separately scaled scores. Compare signs, never their raw magnitudes. A positive lower bound on the minimum puts all roots below $d$. A negative upper bound on the maximum puts all roots above $d$. Certified opposite signs as in the example demonstrate ambiguity. An enclosure touching zero can also mean equality or insufficient arithmetic precision. Increase `bits` for an unresolved numerical sign before spending on new observations. Sorting costs $O(N\log N)$ comparisons, followed by at most two calls to the same rational kernel used for ordinary BAR. No sampling error bound is implied.

## Before changing the starting label

Suppose a forward switch starts at equilibrium and chooses one of K exchangeable molecules to decouple. Could choosing by geometry instead of uniformly give adequate path overlap without changing any dynamics? A quick screen needs neither a free energy estimate nor a fitted selector.

```python
from fractions import Fraction
from rattle_evolve.bar import pilot_overlap

# Synthetic works. Each tuple contains both possibilities for ONE shared start.
report = pilot_overlap([(8, 5)]*1000, [2]*1000, labels=2,
                       paired=True, risk=Fraction(1, 20))
assert (report.cut, report.forward_tail, report.reverse_tail) == (5, 0, 0)
assert report.upper == Fraction(49, 5000)
```

Use signed **physical** work for each process, before adding label corrections. As elsewhere in this module, reverse process work is negated internally. Labels may be any finite set of alternative actions. Either supply one action drawn uniformly conditional on each forward start (`paired=False`, flat sample), or every potential action on the same start (`paired=True`, one row per start). A balanced label histogram alone does not establish conditional uniformity. Within-row randomness may be shared. Pass integers or fractions, preserving repeats. Convert finite recorded binary64 values via `Fraction.from_float`. The confidence guarantee concerns the observable as supplied. Use the same observable on a path and its time reversal after the sign change.

Fix the risk, sampling design, work observable and sample sizes **before** seeing data. Each direction requires iid rows from the claimed pilot law. Do not treat correlated frames as independent starts or remove failed attempts. The future forward selector may use the full initial configuration and past experience. Changing the start distribution, action kernels or reverse protocol invalidates this comparison. Searching across different studies, pilot sizes or observables needs separate error control.

### What the limit covers

Write F for any permitted future forward path distribution and R for the fixed reverse paths in forward orientation. The common mass is $M=\int\min(dF,dR)$. For a raw work cut $h$, define $a=P(W_F<h)$ from the pilot and $b=P(-W_R\ge h)$. In paired pilots take $W_F$ to be the minimum in the row. Then

$$M \le F(W<h)+R(W\ge h) \le c a + b,$$

where $c=1$ for paired data and $c=K$ for uniform pilots. On each side the smaller measure is bounded by the indicated one. Every selected low work is possible in its paired row. For uniform pilots the sum of all K conditional probabilities bounds any mixture. Equality at the cut belongs only to the reverse tail. The code minimizes the empirical right side over observed cuts in a sorted sweep. It returns an upper confidence limit, which can be conservative. A result of one is inconclusive.

For a fixed distribution, one draw per direction can produce either a forward path with density strictly lower under F than R, or a reverse path with density strictly lower under R than F. The sum of these probabilities is at most M. With n independent fresh pairs the chance of at least one such event is at most $1-(1-M)^n$. Count equal densities on at most one side. For example, the synthetic limit gives less than 10% for ten pairs, on the confidence event. This concerns final path likelihoods. It does **not** exclude an accurate estimate. Two reversed Bernoulli laws with probabilities 0.99 and 0.01 can yield perfectly symmetric log likelihood ratios even if all draws favor their generating law.

### Why a data-dependent cut is valid

For each direction and each possible observed tail count $j$, spend $\delta_j=\mathrm{risk}/[2(j+1)(j+2)]$. The sum over directions and counts is at most the requested risk. For any fixed $u$, if **some** nested tail of true mass above u contains only j observations, the number of uniform ranks at most u is at most j. Here use randomized ranks within atoms, counting from the relevant end. That count has the binomial law with parameters n and u. This argument works for both strict and closed tails. Related background on simultaneous distribution bounds appears in [Snell et al., Section 4](https://arxiv.org/abs/2212.13629).

Take the smallest m with $2^{-m}\le\delta_j$. For binomial X and positive integer t,

$$P(X\le j)\le 2^{tj} E[2^{-tX}] \le 2^{tj} \exp[-nu(1-2^{-t})].$$

Use $u=0.7(m+tj)/[n(1-2^{-t})]$, capped at one. The cap is trivial and $0.7>\ln 2$. Choose t by comparing consecutive bounds until they stop decreasing. The sign changes at most once since $j(2^{t+1}-2)-(m+tj)$ increases for positive j. For zero hits take the limit as t grows. This deliberately trades sharpness for rational arithmetic. Simultaneous control across counts justifies choosing a cut after inspection, including ties. The connection to the harmonic overlap in [Hahn and Then, Eq. 17](https://arxiv.org/pdf/0904.0625) requires the appropriate likelihood identity and regularity conditions. A finite-sample BAR root by itself gives no such guarantee.
