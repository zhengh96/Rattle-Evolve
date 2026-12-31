# A relocation changes sign one step later

A position move can preserve the target Boltzmann law yet change what an unadjusted integrator samples. This example asks a more specific question. Starting in **any stationary law of the integrator**, what happens to the same position observable if we insert one move? Compare with leaving the state alone at the same readout time.

| Readout | Enclosed change in mean relative cosine |
|---|---:|
| Immediately after the attempted move | +0.03633549 to +0.03634216 |
| One integration step later | −0.00045650 to −0.00045620 |

These are outward-rounded numerical bounds for the model below. A sign for one readout does not say whether the move improves long-run sampling. Neither value estimates bias in a specific molecular system.

## Run the source example

Use a separate environment with Python 3.12. The installed Rattle-Evolve package does not require these dependencies. Only the dense independent test needs NumPy.

~~~sh
python -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: python-flint==0.8.0 numpy==2.2.6
.venv/bin/python examples/periodic_response/enclose.py
.venv/bin/python examples/periodic_response/test_response.py
~~~

Output gives delay, propagation depth, number of terms visited and lower and upper endpoint enclosures. At depths 0 and 1 both comparisons remain undecided. Depth 19 separates zero. A nonfinite coefficient or an interval containing zero gives no direction. The input is fixed. Changing the potential, drift, move, quadrature or noise requires checking the bounds again.

## What to inherit

When adding a move to a split integrator, record the exact momentum phase, what happens on rejection and the next operation before the observable is read. An effective first check is to condition on the input to the last drift. If the position contains fresh additive Gaussian noise with fixed variance, its Fourier coefficients have a Gaussian envelope. Test the target against this envelope **before** assuming that a harmonic result extends to periodic forces. The envelope can disprove invariance even when it is too weak to determine the change to a chosen observable.

## Model

Two unit masses have positions on circles of circumference 1. Write θ = 2π(x₁−x₂) and U = −cos(θ)/(4π), take unit inverse temperature and F = −∇U. Each step performs a half force kick, a half drift, a thermostat p ← p/2 + √(3/4) ξ, a half drift and a half kick, with independent standard normal ξ. Positions wrap modulo 1. The move chooses either coordinate uniformly, proposes a uniform new position and accepts with min(1, exp(U_old−U_new)). Synchronous momenta stay fixed. In staggered storage v = p−hF/2, this requires adjusting **both** entries for the new force. On rejection nothing changes. There are no constraints or volume changes.

For each fixed h>0 the integrator has at least one stationary law. Its first absolute momentum moment after a step is bounded by half the previous moment plus a finite constant because the force is bounded. The averages of iterates started from a point are tight by this bound and compactness of positions. The step is Feller by continuity and dominated convergence. Telescoping the averages gives stationarity of every weak subsequential limit.

The final drift adds Gaussian noise of variance 3h²/8 in x₁−x₂ conditional on the starting state. Thus the nth position harmonic is bounded in modulus by exp(−3π²h²n²/4). In contrast, let λ=1/(4π). Expanding exp(λ cos θ) as the product of two exponential series gives normalized target cosine coefficient at least exp(−λ)(λ/2)ⁿ/n! for n≥1. This exceeds the Gaussian envelope for sufficiently large n. The move induces an independence Metropolis sampler on θ with a common uniform component of mass at least exp(−2λ). Its unique invariant is the Boltzmann phase law. No stationary law of the integrator can also be invariant for the move.

## Computing the two responses

Set h=1/2 and w=p₁−p₂−sin(θ)/4 after the first kick. With a fresh Gaussian η of variance 3/2,

$$
\theta'=\theta+3\pi w/4+\pi\eta/2,\qquad w'=w/2+\eta-\sin(\theta')/2 .
$$

In stationarity E w² ≤ 6. Iterate the recurrence. The initial term tends to zero in probability. The accumulated noise term has variance ≤2 and the accumulated force is bounded in absolute value by 1. Lower semicontinuity at the weak limit gives the bound (√2+1)² < 6 without assuming a finite starting moment.

The trial relative angle φ is uniform. Let a = min(1, exp((cos φ−cos θ)/(4π))). For delay d = 0 or 1 put t = 3d/4, c = πt/4, b = exp(−3π²d/16). The desired difference is the real part of E[exp(iπtw) D(θ)] with

$$
D(\theta)=b\int_0^{2\pi} a\left[e^{i\phi+ic(\sin\theta-\sin\phi)}-e^{i\theta}\right]\frac{d\phi}{2\pi}.
$$

The sine difference comes from keeping synchronous momentum fixed. The subtraction uses the accepted mass of the old observable. Dropping rejected trials and normalizing changes the question.

The Fourier coefficients of D are real by simultaneous reflection. Write H(k,t) = E cos(kθ+πtw). The change equals the sum of the kth Fourier coefficient times H(k,t). The coefficients are absolutely summable by bounded variation of the first derivative. Using the [Jacobi–Anger expansion](https://dlmf.nist.gov/10.12) before averaging over η gives

$$
H(k,t)=\sum_{j\in\mathbb Z}J_{j-k}(-\pi t/2)\exp[-3\pi^2(j+2t)^2/16] H(j,t/2+3j/4).
$$

Combine identical frequencies before the next recurrence, including simultaneous sign reversal. At t=0 this reduces to the Gaussian observation above. At other frequencies the impulse term is essential.

## Auditing the constants

* Keep |k|≤16. At the initial t, the discarded sum is below 10⁻⁸. For |j|≤5 and omitted k use the [integer-order Bessel bound](https://dlmf.nist.gov/10.14#E4) 0.59ᵐ/m! for order of magnitude m≥12. For other j use the sum of absolute Bessel coefficients ≤exp(1.18)<4 from the generating function, and |j+2t|≥4.5. Including the coefficient bound 2 gives at most 44 times the factorial tail starting at 12 plus 16 times the Gaussian tail at 4.5, 5.5, … with exponent −3π²/16 times the squared argument.
* Use normalized periodic trapezoids in both angles, N=8192 each. At fixed other angle, the real integrand for coefficient k has piecewise second derivative bounded by 2m²+0.32m+1.38 with m=|k|+2. Each phase has first derivative ≤m and second derivative ≤0.6 in magnitude. The acceptance factor has smooth-piece bounds 0.08 and 0.087. Jumps of the first derivative of the integrand sum to at most 0.32. The normalized error per axis is at most π times the derivative variation divided by 4N², by the linear interpolation error kernel including jumps. Thus 24(|k|+3)²/N² covers both axes. Sorting by cosine reduces the grid sums to two running sums. A dense test checks that split.
* At each recurrence, omitted terms with |j+2t|>4 cost at most twice the Gaussian tail from 4 with unit spacing, less than 10⁻¹². Charge all pruned and terminal terms at full absolute weight. At k=0 one may substitute 1 with error ≤3π²t² from the second moment bound. Multiply all errors by enclosing weights. No stopping decision depends on an unchecked floating-point approximation to a moment.
* The calculation trusts [Arb real balls](https://python-flint.readthedocs.io/en/latest/arb.html) and the code. Integer cancellation before multiplying by π avoids a nonfinite power at exact zero. Tests exercise nonfinite rejection and the cancellation case. This is a computer-assisted bound. No proof assistant is required or implied.

For background on the distinction between joint and coordinate bias see [Fass et al.](https://doi.org/10.3390/e20050318). For the harmonic case see [Li et al., equations 55–56](https://arxiv.org/abs/1707.04685). Neither paper supplies the signed intervals above.
