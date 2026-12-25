# Certifying growth on a geometric grid

Suppose a positive quantity increases by a fixed multiple of the smallest grid value that covers it. Does it have a definite long-run growth rate? How do we tell a true periodic pattern from a pattern observed during a short run?

Let the grid be all integer powers of rational $b>1$. For rational $g>0$ and any positive $s_0$, set

$$s_{i+1}=s_i+g b^{\lceil\log_b s_i\rceil}.$$

The quantity we certify is $\lim_{n\to\infty}\log_b(s_n/s_0)/n$. This measures growth in grid levels per update. It can exceed one. Grid ties use the current power.

## Why a finite interval suffices

In logarithmic coordinates the update is the monotone map $F(x)=\log_b(b^x+g b^{\lceil x\rceil})$. It satisfies $F(x+1)=F(x)+1$ even at a jump. This is an application of the [translation number of a monotone lift](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Dynamics/Circle/RotationNumber/TranslationNumber.html). The Python implementation uses the following argument.

Let $u=F^n(0)$. Monotonicity and integer shifts put $F^{jn}(0)$ between $j\lfloor u\rfloor$ and $j\lceil u\rceil$ by induction. Fewer than $n$ additional updates contribute a bounded amount for fixed $n$, since increments are at most $\log_b(1+gb)$. Thus both limiting rates lie between $\lfloor u\rfloor/n$ and $\lceil u\rceil/n$. These bounds hold for every positive integer $n$, so the limit exists. Starting elsewhere changes the position by at most a fixed number of levels, by comparison with the two bracketing integer starts.

Write $s=t b^k$ with $1/b<t\le1$. Add $g$ to t and divide by b until the result is at most one. Each division advances k by one. The total advances from $s_0=1$ give $\lceil u\rceil$. Subtract one for the floor precisely when the last normalized value is less than one. This avoids rounding across jumps. Runtime depends on the number of divisions and the bit lengths of the rational values. Bases close to one and large gains may be expensive. There is no fixed bit cap.

## A checkable return from another agent

A receiver can return a normalized starting value and a list of division counts. A checker accepts only when every count matches and the final normalized value equals the start. Repetition then gives the exact rate as the sum of counts divided by their number.

For a candidate list of length n with positive total p and partial sums $K_i$ before step i, a candidate start is

$$t_0 = g \frac{\sum_{i=0}^{n-1} b^{K_i}}{b^p-1}.$$

This solves the linear recurrence under the proposed counts. It does not verify the rounding conditions. For $b=3$ and $g=1/2$, the start 1 and counts (1,0) close exactly. Reversing those counts at the same start fails. Failure of one candidate never proves absence of cycles.

## A case with no periodic state

With base 2 and gain 1/2 every normalized state in (1/2, 1] advances one level and becomes (t + 1/2)/2. It strictly decreases towards the excluded endpoint. Thus the rate is exactly one, no normalized state is periodic, and even after 100 iterations the basic enclosure is [99/100, 1].

An independent solver suggested checking an invariant interval. The receiver adapted this idea to a separate grid recurrence and implemented `invariant_rate`. On each step, determine k from the included upper endpoint. Advance both endpoints by the same affine rule, adding the gain and dividing by the base k times. If the new lower endpoint is at least 1/base, every actual state has normalized value strictly above 1/base and at most one. All states took the same k. Otherwise the checker abstains. If the final interval lies in the initial interval, the shifts repeat, certifying their average without requiring a periodic state.

For gain 1/2 minus 2⁻²⁰⁰ the same full interval fails on the first update. A reviewer found a narrower certificate. This extends to any integer n ≥ 2. Let δ = 2⁻ⁿ, gain = 1/2 − δ and start in (1 − δ, 1]. For the first n − 1 updates the candidate distance above 1/2 is (start − 1/2 + δ) 2⁻ʲ − δ after j divisions. It stays positive and ends at most 2δ². The next update needs no division and returns to the starting interval. Thus the rate is exactly (n − 1)/n. The first 199 shifts from one agree in the original and perturbed cases at n = 200, yet the rates are 1 and 199/200. The example was designed after learning the method and measures a change in coverage, without estimating a learning effect.

The API accepts only built-in integers and fractions.Fraction values for rational inputs. The checker imposes no CPU or memory quota. Select step and input sizes appropriate to the available budget.

Only the abstract recurrence is covered. A scientific application must justify its own reduction, positivity, tie convention and input uncertainty. No claim about agent performance follows from these examples.
