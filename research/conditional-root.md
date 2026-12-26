# Taking expectations after solving a nonlinear equation

**Question.** One independent draw cᵢ from each finite positive row produces a log estimate F = log x, where

    Σ x/(x+cᵢ) = n/2.

Can we bound the expectation of F and the variance remaining after conditioning without enumerating the joint sample? This note gives one constructive answer. It uses exact rational arithmetic and a uniform analytic error bound. It is a mathematical derivation with tests, without machine-checked proofs or a claim of priority.

## When to use it

Use the actual law of each row, including any conditioning on the source. An application is the equal-count [Bennett estimating equation](https://pubmed.ncbi.nlm.nih.gov/14611511/) with fixed source counts. The result is about recomputing the root after every draw. Solving once with averaged scores need not give its expectation. With a single row, the log estimate equals log c. Give costs 1 and 4 probabilities 3/4 and 1/4. The mean log estimate is log(√2). At x=√2 the averaged score differs from 1/2.

For any square-integrable estimator T, fixed target and observed information G, replacing T by E[T|G] removes E Var(T|G) from the mean squared error. This identity needs the actual conditional law. It does not prove the raw estimator unbiased. Our row product requires conditional independence. Sharing one random row between two estimators can change their covariance. The separate variance bounds here cannot be added to get a bound on the variance of their sum without additional reasoning.

`moments(rows, degree=D)` accepts rational costs and positive integer weights. Clear denominators within each row for rational weights. The interval for the mean uses natural logarithms. The interval for variance concerns repeated complete draws. Given an exact positive tolerance τ, `draws(τ)` encloses the smallest positive count K with Var(F)/K ≤ τ². An exact integer decision requires equal endpoints. Repeated evaluations with the same draws do not satisfy this rule.

## Analytic domain

Write aᵢ=(cᵢ−1)/(cᵢ+1), r=max |aᵢ| for a realization and R for its maximum over the support. Introduce cᵢ(t)=(1+t aᵢ)/(1−t aᵢ). For |t|<1/r all these costs have strictly positive real part. When r=0 the log root is identically zero.

The equation is Σ(x−cᵢ(t))/(x+cᵢ(t))=0. Multiplying by all the denominators gives a polynomial of degree n with constant leading coefficient n. On the imaginary axis x=iy each summand has imaginary part 2y Re(cᵢ(t))/|iy+cᵢ(t)|². At zero the sum is −n. There are no zeros on the axis. At t=0 exactly one zero counting multiplicity lies in the right half-plane. Along any segment from zero in the disk no root escapes to infinity since coefficients stay bounded and the degree is fixed. Continuity of polynomial roots preserves the count. The right-half-plane root is therefore simple everywhere. It is analytic by the implicit function theorem and uniqueness, and none of the cleared denominators vanish there.

The principal F(t)=log x(t) has |Im F|<π/2. Its coefficients bⱼ are real by conjugation. Reversing t inverts all costs and the root, so F is odd. On a circle of radius ρ<1/r the sine coefficients of Im F are bⱼ ρʲ. Integrating the absolute sine over one period gives |bⱼ|ρʲ ≤ 2. Parseval also gives Σ bⱼ² ρ²ʲ ≤ π²/2. Pass to the limit ρ↑1/r in these nonnegative bounds.

## Integer coefficient table

Put u=(x−1)/(x+1), A(z)=n⁻¹ Σ aᵢ/(1−zaᵢ). Substitution gives u=t(1−u²)A(ut). Multiply the right-hand side by an auxiliary variable y. For a functional h(u), [Lagrange inversion](https://arxiv.org/abs/1609.05988) gives the coefficient of yᵏ as

    (1/k) [z^(k−1)] h′(z) (1−z²)^k t^k A(zt)^k.

For degree d in t, only k≤d can enter. Set y=1 after truncation. If A(0)=0 the branch is identically zero near t=0 and the displayed coefficients vanish as well. The needed input for each d,k is [z^(d−k)] E A(z)^k. Its generating function is

    ∏ᵢ E exp(y aᵢ/(1−z aᵢ)).

Take the yᵏ z^(d−k) coefficient and multiply by k!/nᵏ. In a single row, the coefficient of yʲ z^(s−j) for 1≤j≤s is binom(s−1,j−1) E aᵢ^s / j!. Choosing a common denominator B for aᵢ, scaling each table entry by k!, B^d and the product of the row weight sums lets the whole convolution use integers.

### An improvement returned by an independent solver

The initial table used a two-dimensional convolution. Another investigator independently found a faster translation for finite rows while solving a variance problem. The implementation here uses its Pascal identity, truncated by **total degree**. The analytic tail still applies to powers of t.

Put vᵢ=B aᵢ. For a processed prefix let Tₖ be the unnormalized kth moment of Σ vᵢ/(1−zvᵢ). Its zʲ coefficient equals the scaled entry above at d=k+j. For a single possible v in the next row, translate powers by X=v/(1−vz). The result is Σ binom(k,j) Xʲ Tₖ₋ⱼ. Compute this without generating each power separately. For sweep s from 1 to D, visit k from D down to s, adding X times the preceding polynomial to Tₖ. After sweep s, the coefficient of Xʲ times the original Tₖ₋ⱼ is binom(min(s,k),j) by Pascal's identity. Descending order preserves the required previous values. For any P, the coefficients of X P obey qⱼ=v(pⱼ+qⱼ₋₁), starting with zero carry. The prefix keeps only powers through D−k in Tₖ. Higher powers cannot feed back into the triangle. Sum the translated tables using the new row weights.

For h=2 atanh u the derivative is 2/(1−u²). For h=(2 atanh u)² it is 8 atanh(u)/(1−u²). In the first case only odd d contribute. In the second only even d contribute. After extracting z^(d−k) from A, the remaining exponent is 2k−d−1. This gives the signed binomial terms and odd reciprocals in the code. To form the **variance series**, subtract the square of the mean series keeping only powers through D. Squaring the numerical value of the truncated series would retain unaccounted terms of higher order.

## Tail bounds

Let q and e be the first odd and even degrees above D. For the mean, average 2r^q/(1−r²) over realizations. For the variance, denote by gⱼ=bⱼ−E bⱼ the centered coefficients. On normalizing by Rʲ, the expected squared sequence norm is at most π²/2 by Parseval and centering. Cauchy–Schwarz against its reversed prefix shows

    |[t^d] Var F(t)| = |Σ E gⱼ g_(d−j)| ≤ 5 R^d.

Here the analytic series uses E F(t)²−(E F(t))², with the ordinary variance interpretation on the real axis only. A second bound follows from two independent copies. The variance is half the expected squared difference. For a pair, normalize both coefficient sequences by the larger radius M. Their difference has squared norm at most 2π², so half the absolute coefficient is at most 10 M^d before expectation. Thus the variance tail is bounded by the smaller of 5 R^e/(1−R²) and E[10 M^e/(1−M²)]. The distribution function of r is the product of the row probabilities of |aᵢ| below or equal to each threshold. Square that product for M. This can help when outliers are very rare.

## Limits

With S support entries in total, the translated moment table takes O(S D³) arithmetic operations and O(D²) live table entries. The radius calculation scans all row entries once per distinct absolute value. Bit complexity depends on B, degrees and input weights. Large coprime denominators, costs far from one or high precision can make this approach impractical. Large positive and negative work values may give R extremely close to one. Dividing all costs by a fixed common scale rescales x by the same factor and preserves variance. Account for the log of that scale separately in the mean. These results exclude correlated row draws and unequal target mass. No production sampling speedup follows from avoiding enumeration.
