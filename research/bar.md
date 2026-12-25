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
