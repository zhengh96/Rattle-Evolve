# Checking a finite-sample Bennett root

The input is a pair of lists of dimensionless forward and reverse works. The reverse values use the reverse-process convention of [PyMBAR's BAR interface](https://pymbar.readthedocs.io/en/stable/other_estimators.html). With $q=n_F/n_R$ and $g(x,k)=1/(1+k e^x)$, solve

$$R(d)=\sum_{w\in F}g(w-d,q) - \sum_{w\in R}g(w+d,1/q)=0.$$

This is a numerical reference for a given sample. It says nothing about sampling bias, uncertainty, correlations or the physical accuracy of a free energy. Consult [Bennett (1976)](https://doi.org/10.1016/0021-9991%2876%2990078-4) for the estimator.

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
