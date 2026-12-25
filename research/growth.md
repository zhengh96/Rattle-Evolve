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

Only the abstract recurrence is covered. A scientific application must justify its own reduction, positivity, tie convention and input uncertainty. No claim about agent performance follows from these examples.
