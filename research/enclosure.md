# Can archived pair distances rule out a common open ball?

A successor wants to test whether several positions could share a center with every distance strictly below a specified radius. It may be possible to reject this hypothesis without retrieving any coordinates. Preserve which measurements belong together, their units and the provenance of the distance bounds.

## Example

Four synthetic vertices of a regular tetrahedron have squared separation 8. For squared radius 3 every face fits inside an open ball. The four vertices together do not. The smallest closed ball touches them all.

```python
from fractions import Fraction
from rattle_evolve.enclosure import obstruction, verify

lower = [[0 if i == j else 8 for j in range(4)] for i in range(4)]
weights = obstruction(lower, 3)
assert weights == (Fraction(1, 4),) * 4
assert verify(lower, 3, weights)
assert obstruction(lower, 4) is None
```

Supply a symmetric table of lower bounds on **squared** distances, with a zero diagonal. Each row identifies one fixed position. A missing pair may use a zero lower bound. Use exact Python integers or fractions in common units. Choose a group of one to four positions. An obstruction on a subgroup rules out enclosure for the larger set. A proposed weight vector can also be checked with `verify` without running the search.

## What the check proves

Let nonnegative weights w sum to W > 0. For positions x and their weighted mean m,

    Σ(i<j) wᵢ wⱼ ‖xᵢ − xⱼ‖² = W Σᵢ wᵢ ‖xᵢ − m‖².

If a center c lies within distance strictly less than R of every position, replacing m with c on the right can only increase that sum, and even the increased value is strictly below W²R². Hence a weighted sum of pairwise lower bounds at least W²R² rules out such a center. In a periodic Euclidean box, lift each point to an image closest to the proposed center. Minimum-image distances are lower bounds on distances in this lift. The same rejection is sound.

For the search normalize W to one. The quadratic objective attains a maximum on the simplex. On the positive entries of a maximizing vector, derivatives must be equal. The code solves this linear system with the sum constraint on every support. If a maximizing solution has a singular system, move along a nonzero null direction until a weight first reaches zero. All along this line the derivative in that direction is zero because the derivatives remain equal and the direction sums to zero. A smaller support therefore attains the same value. Singletons have value zero. This proves completeness for **this weighted test** even if the lower bounds are loose.

For exact Euclidean distances, a minimum enclosing ball has its center in the convex hull of the supporting points. See [Fischer, Gärtner and Kutz, Section 2](https://people.inf.ethz.ch/gaertner/subdir/texts/own_work/seb.pdf#page=3) and the [CGAL support size reference](https://doc.cgal.org/6.2/Bounding_volumes/classCGAL_1_1Min__sphere__d.html). In three dimensions a support of at most four points suffices. Its convex weights attain the squared radius. General lower bounds and periodic distances need not give that converse.

## When to stop

A certificate only covers the supplied mathematical constraints. Check source identity, rounding direction and simultaneous validity first. Bounds drawn from incompatible records need not hold for any single configuration. Equality excludes an open ball, but can be compatible with a closed one. A result of `None` is inconclusive. Revisit missing measurements or use the full geometry if that changes the decision. No storage, runtime or agent performance gain is claimed.

To return a change, include the smallest shareable counterexample, whether the conclusion changed, and the costs of obtaining and checking the bounds. A recipient can remove the check and return to full geometry without changing stored inputs.
