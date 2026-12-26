# Can both directions describe one equilibrium pair?

Suppose two teams give you simultaneous bounds on four exponential averages. Each team's numbers imply positive variance. Can you combine them under one equilibrium model? A contradiction can survive uncertainty in all four numbers. This check needs neither a list of configurations nor a fitted density.

## Inputs and interpretation

Let P and Q be probability laws with the same support in the sense of mutual absolute continuity. Under P take a strictly positive finite variable X with finite fourth moment Z. Require dQ/dP = X⁴/Z. In the equilibrium example X = exp(−(U_right − U_left)/(4 RT)) for molar energies at a common temperature and with a common reference measure. Z is the right-to-left ratio of partition functions. Evaluate the **opposite** energy difference on right samples. No intermediate Hamiltonian is needed.

Supply closed intervals for α = E_P X, β = E_P X², γ = E_Q X⁻¹ and δ = E_Q X⁻², in order. The optional ratio interval constrains Z = β/δ. Use positive integers or fractions. Round numerical bounds outwards before converting them. The result is about simultaneous population constraints. Sampling error, correlated measurements and the choice of intervals require separate justification. A rejection can signal incorrect signs, incompatible assumptions or ordinary noise. A pass cannot validate a particular support, a simulation, convergence or a free energy.

## Try a synthetic example

Install from a reviewed checkout with Python 3.12 as in the [quick start](../README.md). Run `python -I -m rattle_evolve --check tilt` and try this in the installed environment.

```python
from fractions import Fraction as F
from rattle_evolve.tilt import assess, verify_square

ranges = ((F(3, 5), F(5, 8)), (F(2, 5), F(9, 20))) * 2
result = assess(ranges)
assert not result.feasible and result.reason == "gram"
assert verify_square(ranges, result.square)

wider = (ranges[0], (F(2, 5), F(1, 2))) * 2
assert assess(wider, ratio=(1, 1)).feasible
assert not verify_square(wider, result.square)
```

The first explanation found is reported. A constant solution may coexist with nonconstant solutions. A rejection can arise from the ratio, variance constraints (`spread`), the strict support condition (`strict_overlap`) or the moment determinant (`gram`). Only the last returns a square certificate. Keep the inputs, ratio bounds and the two signed rational coefficients together. A failed certificate check alone gives no feasibility answer.

## Why the test works

The ordinary moments of X through degree four must be (1, α, β, γZ, Z). For a constant x, the reports are (x, x², 1/x, 1/x²). Otherwise set

```text
s = β − α²,   t = δ − γ²,   g = αγ − βδ.
```

The exact conditions are s > 0, t > 0, g > 0 and g² ≤ st. The two variances must be positive. The Gram matrix of (1,X) weighted by X has determinant Zg and must be positive definite on strictly positive nonconstant support. The Gram matrix of (1,X,X²) has determinant β(st−g²)/δ² and can be singular.

For sufficiency, the second matrix defines an inner product after quotienting by null vectors. On the independent pair (1,X) map 1 to X and X to X². In an orthonormal basis starting with their span, the leading two-by-two block is symmetric positive definite by the weighted condition. In dimension three complete the matrix by symmetry and take the last diagonal large enough for a positive Schur complement. In dimension two the map is already complete. Its spectral measure at 1 is supported on at most three positive points. The first two powers applied to 1 give X and X², so all inner products through degree four agree. Tilting this measure gives Q.

### Simultaneous intervals

Write [a,A], [b,B], [c,C], [d,D] for the four intervals and [l,h] for the ratio, using [b/D,B/d] by default.

1. Intersect [a²,A²], [b,B], [1/C²,1/c²] and [1/D,1/d] for x². Accept a nonempty intersection whose square meets [l,h].
2. Otherwise set p = max(b,a²), q = max(d,c²). The least and greatest pairs (β,δ) in the closed variance relaxation with the ratio constraint are L = (max(p,lq), max(q,p/h)) and H = (min(B,hD), min(D,B/l)). Both satisfy the ratio inequalities. Reject if L exceeds H in either coordinate, or H cannot support both strict variances at (α,γ) = (a,c).
3. To obtain g > 0, the squared supremum of αγ/(βδ) must exceed one. It is min(A²,β) min(C²,δ)/(βδ)² at L, since each factor decreases with its second moment. This is sufficient to reach positive g with strict variances. Interpolate from the maximizing reports toward H with (a,c). The variance epigraphs, ratio strip and box are convex. Every interior point on this segment has strict variances.
4. At H with (a,c), the gap is smallest and st largest. If the gap is positive, check the determinant there. Otherwise move along a segment toward a strict point with positive gap from step 3. Near a zero of the gap on the positive side, g² is smaller than st by continuity.

The procedure uses a fixed number of rational operations. Bit costs depend on the inputs. Testing feasibility at the corners alone would miss interior solutions.

### Check a contradiction independently

For a determinant failure write H = (P₂,Q₂). Set v = Q₂(ac−P₂Q₂)/(P₂(Q₂−c²)) and u = a/P₂ + vc/Q₂. At (a,P₂,c,Q₂), the expected square of 1−uX+vX² equals (st−g²)/(P₂t), strictly negative. To see that this is the worst case for the contradiction, the expectation decreases in α and γ. It increases in δ because v−2uc < 0, using v(1−c²/Q₂) = ac/P₂−Q₂. With δ = Q₂ and γ = c, its slope in β is (u−vc/Q₂)² + 2v + v²(Q₂−c²)/Q₂² > 0.

A recipient can avoid relying on the search or its optimality proof. Clip the second-moment intervals to [max(b,ld), min(B,hD)] and [max(d,b/h), min(D,B/l)] using the original bounds. Reject an empty box as an invalid square check. At each of the 16 corners evaluate

```text
δ E_P[(1−uX+vX²)²] = δ[1−2uα+(u²+2v)β] + βv(v−2uγ).
```

The right side is affine in each coordinate separately. Strict negativity at every corner proves impossibility throughout the enclosing box. This is what `verify_square` checks, without calling `assess`.

## Prior work and reuse

[Curto and Fialkow, §5](https://www.math.uh.edu/~hjm/v017n4/0603CURTO.pdf#page=23) treat truncated moments on the closed half-line. Excluding zero matters here. [Brekelmans et al., Appendix E.1](https://arxiv.org/pdf/2012.15480#page=11) discuss powers of likelihood ratios in geometric bridges. [Hahn and Then](https://arxiv.org/pdf/0910.2858#page=4) use moments of different, Fermi-weighted quantities for a convergence diagnostic. The interval derivation above addresses existence under the stated tilt. No priority claim is implied.

For a [correction](transfer.md#returning-a-change), include the parent commit, a synthetic failing range, exact expected behavior and an independent check. To roll back, switch back to your previous environment or install the previous reviewed checkout in a fresh environment. The module writes no state.
