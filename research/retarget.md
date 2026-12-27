# Can an old sampler meet a second-moment limit after the target changes?

A colleague built a proposal Q for a normalized target R. The archive certifies that the second moment of the importance weights, ∑ Rᵢ²/Qᵢ, is at most C. A new target P is proportional to Rᵢwᵢ, where positive multipliers obey max(w)/min(w) ≤ B. Can you reuse Q without recomputing the moment over every state?

## Try it

```python
from fractions import Fraction as F
from rattle_evolve.retarget import guarantees

assert guarantees(F(17, 16), 4, limit=F(425, 169))
assert not guarantees(F(17, 16), 4, limit=F(5, 2))
```

True guarantees ∑ Pᵢ²/Qᵢ ≤ limit for all compatible positive probability laws on a common finite space. False means that the two numbers alone allow a counterexample on some finite space. More information about the actual laws could still settle the decision. Keep the identities of R and Q, the supporting evidence for C and the assumptions behind B.

For dimensionless energy changes with range width at most d over **all** states, take B ≥ exp(d), rounding up. A constant offset has no effect. A sampled maximum or an empirical second moment has no automatic coverage guarantee. A bound on this moment does not certify the error of a particular observable, independence of draws, or a runtime improvement. To compute the original moment for small tables, see [the proposal guide](proposal.md).

## Sharp envelope

Write a = √(C−1). The least uniform upper bound is

    C(B+1)² / [2√B − (B−1)a]²      if B(C−1) < 1
    1 + B²(C−1)                     otherwise.

With B = 1 it is C. With C = 1 it is (B+1)²/(4B). Multiplying that last expression by C in general is unsafe. Take R = (2/5, 3/5), Q = (1/5, 4/5) and w = (2, 1). Here C = 5/4, but the new moment is 365/196, greater than 45/32.

## Derivation

Suppose B > 1 and rescale the multipliers into [1,B]. Split each state in both R and Q in the same proportions between a multiplier B and a multiplier 1, preserving its mean multiplier. Discard zero shares. This preserves the normalization of the changed target and the original moment. Convexity of the square can only increase the new moment.

Let r and q be the two laws' respective probabilities of the high group. Let T be the original moment and t its high-group part. If either group is empty, the new moment is at most C. Otherwise Cauchy–Schwarz gives

    r²/q + (1−r)²/(1−q) ≤ C,
    t ≤ C − (1−r)²/(1−q).

The new moment is [T+(B²−1)t]/[1+(B−1)r]². For fixed r, the upper bound obtained by putting T = C and using the bound on t is largest at the smallest feasible q. There the first inequality is tight and q ≤ r. Both bounds are attained by a two-state model, with r = q + a√(q(1−q)).

Set x = √(q/(1−q)), so x > 0 and ax < 1. The new probability of the high state is p = Br/[1+(B−1)r]. Its moment is 1 + g² with

    g = (p−q)/√(q(1−q))
      = [Ba + (B−1)x + ax²] / [1 + (B−1)ax + Bx²].

The derivative has the sign of

    (1 − a√B − (√B+a)x)(1 + a√B + (√B−a)x).

The second factor is positive because ax < 1. If a√B < 1, the maximum is at x = (1−a√B)/(√B+a). Otherwise take x down to zero. Substitution gives the two branches above. In the latter branch with B > 1 the supremum is approached by positive laws, which is enough for a non-strict guarantee. The singleton space by itself would always have moment one.

For an exact rational limit H ≥ C, in the first branch the denominator before squaring is positive. Define S = H[4B + (B−1)²(C−1)] − C(B+1)². The comparison requires both S ≥ 0 and S² ≥ 16H²B(B−1)²(C−1). The implementation checks these with exact rational arithmetic.

[Binette, Corollary 2](https://arxiv.org/pdf/1805.05135#page=1) treats f-divergences with extremal likelihood ratios between two laws. The calculation here allows an old second-moment constraint against a third law, Q. This derivation makes no priority claim.
