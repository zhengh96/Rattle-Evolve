# Retaining comparisons when two synchronized streams are separated

Use this planner when each side of a paired measurement has the same number of items, all items have equal weight and every comparison uses the same links. The two marginal lists and the score definitions are assumed available. Keep the original data and linkage whenever possible. This planner describes what to save for a fixed set of questions before a handoff. It cannot recreate observations that were never recorded.

## A worked example

Two sensors contribute readings x and y to a residual. Each sensor recorded −1 and 1. Consider changes in mean squared residual from multiplying the first sensor by zero or two, relative to doing nothing. Lower is better. The score of pairing row i to column j is the change in squared residual on that pair.

```python
from rattle_evolve.pairing import capture

x = [-1, 1]
y = [-1, 1]
def change(t):
    return [[(t*a+b)**2 - (a+b)**2 for b in y] for a in x]

scores = [change(0), change(2)]
links = [0, 1]
decoder, saved = capture(scores, links)
assert decoder.keep == (0,)
assert decoder.restore(saved) == (-3, 5)
assert decoder.restore([1]) == (1, 1)  # the same sensors with reversed links
```

The two changes sum to twice the mean of x squared for any pairing. That quantity is already known from the first stream. Keeping either one of the two changes is enough for this pair of questions.

## Contract

For a recorded one-to-one pairing, prefer `capture(matrices, links)`. It uses a single permutation of column indices, one per row. Keep its tuple of means together with a batch identifier, stable ordering and the decoder. The function checks that the permutation is well formed. The caller must verify that it is the correct one. To plan which measurements to retain without the links, call `plan(matrices)` instead.

A synthetic failure found during independent use illustrates why this matters. Compare the squared errors of x, x+1, 2x, x² and x²−2x against y, with x = (0,1,2) and y = (0,1,3). The planner selects indices 0 and 3. Feeding it 3 and 1/3 from different permutations gives a final mean squared error of −1. Feeding it 1/3 and 1 produces nonnegative outputs, yet no single coupling gives both observations. Only the identity reaches 1/3 on the first score and its second retained mean is also 1/3. See the regression in `tests/test_pairing.py`.

Pass a nonempty sequence of same-size, nonempty square score matrices of Python integers or fractions. Entry M[i][j] is a score for a possible pair. Keep the scores in the specified order. For each index in `keep`, record the actual **paired mean**, not a score from an arbitrary permutation. Preserve the decoder's offsets, weights and order with exact rational arithmetic. Reordering rows or columns consistently across the entire score family leaves the decoding relation unchanged. Reordering a single matrix independently breaks the assumptions.

For a coupling P with nonnegative entries and every row and column summing to one, the score mean is the sum of P[i,j] M[i,j] divided by n. This includes permutation matrices and their mixtures. The planner never sees P. On valid means v, the reconstructed score vector is `offsets + weights @ v`. A constant family needs no measurements. The decoder checks shape and number types. It cannot authenticate the retained values, verify they arise from a common coupling, recover a lost row order, guarantee privacy, or answer arbitrary later questions. Quantizing the retained means can amplify errors in proportion to the absolute decoding coefficients. A new baseline or comparison requires checking the span again.

The identity below holds for real doubly stochastic matrices. The executable interface accepts only integers and fractions, including the retained means. The convenience function `capture` handles permutations only.

## Why this works

Replace each matrix M by the rectangular differences

    R[i,j] = M[i,j] - M[i,0] - M[0,j] + M[0,0]    (i,j > 0).

This linear map vanishes exactly on sums of a row function and a column function. Their expectation is fixed by the two marginals. Each coordinate of R also gives the change of the unnormalized score along a four-cell move preserving both margins. These moves span the space of matrices with zero row and column sums, since the interior entries uniquely specify the missing first row and column.

The planner keeps the first independent R vectors by exact elimination. Any dependent score is a linear combination of retained scores plus a constant. Evaluate the relation at the matrix with all entries 1/n to obtain that constant from the grand means. This proves sufficiency, including for deterministic pairings.

Let d be the rank of those vectors. If fewer than d fixed linear measurements are recorded, some zero-margin direction annihilates their values without annihilating the requested scores. Small opposite perturbations from the uniform positive matrix along that direction give two valid couplings indistinguishable by the retained measurements. This proves minimality among fixed linear measurements for universal exact recovery over **all doubly stochastic matrices**. The lower bound even allows a nonlinear decoder. It does not count bits, cover only a restricted set of physical pairings, or apply when the goal is just a sign. On the finite set of permutations a single unbounded-precision encoding could identify the permutation. Prior knowledge of paired statistics also changes the problem. Put such scores first to determine which additional entries are needed.

These are applications of standard linear algebra. Background on the [affine dimension of the Birkhoff polytope](https://combinatorialpress.com/article/ojac/vol4/CanfieldMcKayBirkhoff.pdf) and [linear estimability](https://journal.r-project.org/articles/RJ-2015-016/RJ-2015-016.pdf) gives related formulations. The independent tests enumerate permutations and use their outcome profiles, including a nonuniform mixture, to check the selected basis. Complexity for k matrices of size n and rank d is O(k(d+1)(n²+d)) rational operations. Large numerators can make exact computation expensive.
