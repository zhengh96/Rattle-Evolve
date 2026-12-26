# Can a pair of populations meet both sampling budgets?

**Checking each direction separately can miss a conflict.** A population that makes one estimate precise may make its reciprocal estimate very noisy. This module asks if *any one pair* can achieve both caps.

## Direct estimates only

Use the [tilt assumptions and order](tilt.md), with exact population reports (a,b,c,d) instead of intervals. X is strictly positive, Z = E_P X⁴ = b/d and W = dQ/dP = X⁴/Z. The two normalized second moments are

    F = E_P W² = E_P X⁸ / Z²
    G = E_Q W⁻² = Z E_P X⁻⁴.

For the sample mean of X⁴ under P, n independent draws give squared relative root mean squared error (F−1)/n. For the sample mean of X⁻⁴ under Q use G instead. The cap for n draws and relative RMS target e is 1+n e². A failure excludes that joint budget or the reports themselves. A pass gives an existence result. It cannot determine the actual unknown pair's precision. Correlated trajectories, uncertainty in the four inputs, log transformations, inversion of an estimate, self-normalization and bridge estimators need their own analysis.

## A synthetic decision

From a [reviewed installation](../README.md), run `python -I -m rattle_evolve --check budget`. All inputs must be positive integers or exact fractions.

```python
from fractions import Fraction as Q
from rattle_evolve.budget import assess, symmetric_floor

row = (Q(106, 125), Q(4, 5)) * 2
cap = 1 + 250 * Q(1, 10)**2
assert symmetric_floor(row[1], row[3]) == Q(13, 4) < cap
assert assess(row, cap, 100).feasible
assert assess(row, 100, cap).feasible
assert not assess(row, cap, cap).feasible
exact = Q(22873, 6480)
assert assess(row, exact, exact).reason == "touch"
```

Masses (81,28,16)/125 on (2/3,1,3/2) give those reports, Z=1 and F=G=22873/6480. The smallest common budget is therefore 253 independent draws per direction at relative RMS 10%. This is the best case compatible with the reports.

The `reason` field identifies inconsistent reports (`inconsistent`), a unique law (`constant` or `two_sites`, check `feasible`), an unreachable one-way cap (`limit`), a simultaneous conflict (`joint`), or a feasible pair on or inside the budget boundary (`touch`, `slack`).

## If only the half-work means b and d are available

Let ρ = E_P √W = √(bd). On the law with density √W/ρ relative to P, set Y=√W+1/√W. Then E Y=2/ρ. Convexity on Y≥2 gives

    F+G = ρ E[Y³−3Y] ≥ 8/(bd)−6.

For 0 < bd ≤ 1 the smallest common cap given **only b,d** is 4/(bd)−3. To attain it, choose r≥1 with r+1/r=2/ρ. Give W the two values r² and r⁻² with P masses 1/(1+r²) and r²/(1+r²). Take X=(bW/d)^(1/4). Then E_P W=1, tilting exchanges the masses and both costs attain the common cap. If b and d have simultaneous upper bounds B and D, substituting min(1,BD) for bd still gives a necessary lower bound. Additional reports may increase it.

## Why exact point reports reduce to one variable

The [compatibility test](tilt.md) gives the moments (1,a,b,Zc,Z) and handles the constant case. In rank two the zero-norm quadratic fixes the two nodes, and total mass and mean fix their probabilities. In full rank consider any feasible law. Its finite eighth moment permits compression of multiplication by X to the polynomials of degree at most two. In the orthonormal polynomial basis ordered by degree with positive leading coefficients, the compression is a strictly positive definite tridiagonal matrix J. Its two off-diagonals are positive, so 1 is cyclic. The spectral law at 1 has three distinct positive nodes with positive masses. It agrees through degree four because the first two powers applied to 1 yield X and X². It also matches the fifth moment by the multiplication form evaluated at X².

For each of x⁸ and x⁻⁴ interpolate the function and its derivative at all three nodes by a polynomial of degree at most five. The error at another x>0 is the sixth derivative at an intermediate point times the squared product of the three distances, divided by 6!. Both sixth derivatives are positive. This argument works on a compact interval containing x and the nodes, however far apart they are. The interpolant has the same expectation before and after compression. Thus the **same** three-node law lowers or preserves both costs.

Conversely, all entries of J except its last diagonal follow from the reports. Its leading two-by-two block is strictly positive definite, so its determinant p is an increasing affine function of that last diagonal. Every p>0 gives a positive definite completion matching the first four moments. Every three-node law is represented this way, since the three polynomials span all functions on those nodes. The determinant is their product. Reversing the tilt replaces the nodes by reciprocals, so the reverse determinant is 1/p.

### Computing the frontier

The forward cost A(p) is the first diagonal of J⁸ divided by Z². Each positive path contribution is a product of entries. The last diagonal is affine in p with positive slope and positive intercept by the Schur complement. A path there and back uses at least four steps, leaving at most four occurrences of that diagonal. All four nonconstant coefficients are positive. The reverse cost B(1/p) has the same form with exchanged reports. Hence the one-way infima A(0), B(0) are excluded in full rank.

The implementation avoids eigenvectors. With m₃=Zc and D=a m₃−b², the nodes solve x³−Sx²+Rx−p=0. Take expectations of this equation and its product with x to get

    S = (aZ−b m₃+(b−a²)p)/D
    R = (bZ−m₃²+(m₃−ab)p)/D.

Starting from the known moments, compute mⱼ = S mⱼ₋₁ − R mⱼ₋₂ + p mⱼ₋₃ through j=8. In rank two, p=0 appends a root at zero to the vanishing quadratic without assigning it mass. Apply the same recurrence separately to the reversed reports.

When both caps U and V exceed the one-way infima, the largest allowed p is the sole positive, simple, rising zero of A(p)−U. At this root check the sign of p⁴(B(1/p)−V). A nonpositive sign suffices because the reverse cost decreases with p. Starting with these two polynomials, append negative remainders until division is exact. The variation count at 0⁺ minus that at positive infinity gives this sign. To see why, divide the chain by its common polynomial factor. This preserves variations off the zeros. Each internal zero has neighbors of opposite signs. The first polynomial's rising crossing accounts for the sole change unless the root is shared, in which case it disappears and the difference is zero. Only rational arithmetic is needed.

## Background and returning a change

[Sanz-Alonso and Wang](https://arxiv.org/pdf/2009.10831) relate importance sampling to chi-square divergence. [Guntuboyina et al.](https://arxiv.org/pdf/1302.0336) study joint ranges of divergences. [Sturm–Tarski](https://isa-afp.org/browser_info/current/AFP/Sturm_Tarski/document.pdf#page=1) gives the more general root-sign framework. These references do not establish sampling coverage for supplied data.

This extends the earlier compatibility check. The reciprocal node product lets one recurrence handle both directions. To [return an improvement](transfer.md#returning-a-change), include a synthetic or symbolic counterexample, parent revision, independent check, assumptions and costs. To roll back, switch to the previous environment or reinstall its reviewed revision separately.
