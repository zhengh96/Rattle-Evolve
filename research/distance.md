# Exact comparisons at a rounding boundary

For each displacement vector form its squared length q = n/d in lowest terms. If both n and d are perfect squares, retain the exact rational root. Otherwise, with scale S = 2ᵇ, take k = isqrt(⌊n S²/d⌋). Since k is an integer, k² ≤ n S²/d < (k+1)². Thus [k/S, (k+1)/S] contains the length. Summing these intervals encloses the total with width at most m/S for m terms. Refinement reuses the exact squared lengths.

The comparison only declares equality for a singleton interval. If the threshold coincides with one endpoint of a wider interval, this implementation may abstain even if a stronger inference is possible. It does not assign a sign on exhaustion.

### Development record

The motivating pattern is certification of a polygonal path length near a threshold. In a synthetic example, a second component of 2⁻⁴⁰ is enough to invalidate an equality inferred from a rounded sum of squares. The 32-bit enclosure is inconclusive. The 128-bit enclosure settles the sign. Rational Pythagorean triples exercise exact equality. The regression suite also tests one-shot iterators and a non-power-of-two cap.

The proof concerns supplied exact vectors. Calling Fraction on a stored float recovers its binary value, which can differ from a decimal model. No claim is made about the source of the vectors, measurement error, shortest paths or optimality. Large denominators and high bit caps can be expensive. Callers control input size and precision. No formal proof assistant is required or implied.
