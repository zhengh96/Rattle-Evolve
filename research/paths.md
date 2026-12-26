# When separate intervals never settle a tie

Suppose a robot takes two displacements of (1, 1) while another takes one displacement of (2, 2). Both lengths are irrational. Even arbitrarily tight rational intervals computed separately will overlap. Subtracting the expressions gives 2√2 − √8, which vanishes exactly.

A recipient working from the distance and reference code was given this tie and asked to maintain the tool. It returned signed root normalization, products, rank-limited sign decisions and bounds. The module keeps the returned comparison functions, with shared path parsing in the distance module. The maintainer of this repository integrated it, added separate tests and wrote these notes. The tie was supplied. It provides no evidence of independent problem discovery or of improvement on unseen problems.

## Semantics

* `compare_paths(left, right, threshold=t)` encloses length(left) − length(right) − t. The paths contain displacements. Empty paths have length zero. Inputs with shared single-pass iterators should be materialized before use.
* `compare_roots(terms, constant=c)` encloses c + Σ w√q, given (w, q) pairs. Both inputs must be exact integers or fractions, with q ≥ 0. A strict decision always has an interval excluding zero. Equality returns [0, 0]. An unresolved interval still bounds the result.
* `normalize` combines like roots and `multiply` expands two signed root sums. Normalize a **difference** to check equality. Different calls can pick different representatives for the same square class.

## Why it works

For the first enclosure each signed term is ±√(w²q). An irrational root between adjacent grid points a and b is at least (w²q − a²)/(2b) above a and at least (b² − w²q)/(2b) below b. Applying this to one term can separate a bound touching zero. Rational terms are evaluated exactly.

For a remaining ambiguity, two positive radicands belong to the same class if their ratio is a rational square. Combine coefficients after rescaling. The empty result proves equality. For completeness, choose independent square classes one at a time. Previously selected generators have independent sign changes in their field, and their products have distinct sign patterns. A new square root in that field would be mapped to itself or its negative by every sign change. Its expansion would have only one pattern, so its class would already be a product of previous classes. Otherwise the extension is quadratic and both signs are possible. Induction gives linear independence of distinct classes, including the rational class. See [Klazar's elementary argument](https://kam.mff.cuni.cz/~klazar/tomek_pr.pdf) for the squarefree case.

If interval refinement still fails, and the independent class count fits the cap, write the expression as A + B√d. Resolve A and B recursively. If their signs differ, the sign is that of A times that of A² − dB². A lower bound on the absolute difference of squares divided by an upper bound on |A| + |B|√d gives a certified margin. This removes one generator from the sign problem. For equal signs, add magnitude lower bounds. All bounds are rational.

## Limits and withdrawal

The default precision limit is 256 bits of absolute dyadic refinement. The default rank limit is 4. A zero rank limit disables recursive sign evaluation and keeps cancellation. Comparison of square classes can take quadratic work in the number of terms. Dense recursive arithmetic can take O(4^k) rational operations at rank k, with coefficient growth in addition. Caps do not bound memory or elapsed time on untrusted input. This interface does not handle arbitrary nested radicals, measurement uncertainty or general path optimization.

To withdraw, remove uses of the paths module and reinstall the parent revision `5bc9430` in a clean environment. A pair of overlapping length intervals alone cannot settle a tie.
