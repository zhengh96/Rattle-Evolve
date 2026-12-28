# Before you reuse a two-measurement design

You have predictions for a finite list and can afford two measurements. An earlier agent recommends a distribution on pairs. How often can you follow it while limiting the extra variance if one or two predictions are badly wrong?

This exact check asks about **at most two nonzero prediction errors**. It gives a stress test before any outcomes are available. Dense errors, model bias in the target itself and multiple rounds of adaptation require separate analysis.

## Try it

Use Python 3.12 or later in a repository checkout. No install or external data required.

```sh
cd examples/pair_risk
python pair_risk.py
python test_pair_risk.py
```

```python
from fractions import Fraction as Q
from pair_risk import audit

# Pairs 01, 02, 03, 12, 13, 23 in this order.
result = audit(4, [1, 0, 0, 0, 0, 1], cap=Q(5,4), steps=100)
print(result.safe_share, result.rejected_share)  # 3/25 13/100
print(result.residual)  # an error vector that breaks the cap at 13%
```

The candidate picks either 01 or 23 with equal probability. Uniform sampling picks among all six pairs. Both include each item with probability 1/2. A single missed error costs the same under either design. With residuals (1, 1, 0, 0), the candidate has three times the uniform variance. A coin choosing the candidate with probability t gives a ratio of 1 + 2t for this vector. With a 25% allowance, 12% passes and 13% fails. The witness returned by the program need only violate the allowance.

## Apply the decision

Supply n ≥ 3, an integer or Fraction weight for every unordered pair in itertools.combinations order, a variance multiplier of at least one and a positive integer grid denominator. Use zero for pairs the candidate never draws. The uniform alternative requires **all pairs to be measurable**. Every item must have positive total weight. Weights are relative and need no normalization. For an exactly specified floating-point weight use Q.from_float explicitly.

Flip a coin **once per list** before drawing a pair. With the returned probability use the candidate, otherwise use uniform sampling. Record which design ran. In the correction below use the inclusion probabilities **of the selected design**. Averaging the probabilities first and using those for correction changes the estimator.

For observations y, predictions b fixed before the coin flip and residuals r = y − b, estimate the mean by

    mean(b) + sum(r[i] / pi[i] for i in selected_pair) / n.

Both estimators use the same b. Both are unbiased under the specified design. An agent changing b must compare predictions separately. The guarantee concerns expected squared error over draws. A single realization may rank the plans differently.

## Why the check works

The covariance C of the inclusion indicators divided by their marginal probabilities has diagonal 1/pi[i] − 1. Its off-diagonal entries are p[i,j]/(pi[i] pi[j]) − 1, where p is the law of the unordered pair. Let U be the same matrix for uniform sampling. The two variances are rᵀCr/n² and rᵀUr/n². The coin adds no between-design variance because both means agree.

For a requested cap c and candidate share t, every error vector on at most two coordinates meets the allowance exactly when every two-coordinate principal block of (c − 1 + t)U − tC is positive semidefinite. Nonnegative diagonals and a nonnegative determinant suffice. If either check fails, the code constructs a rational negative direction. Its scale is arbitrary. A particular physical model may rule it out. Every constraint is affine in t and holds at zero, so binary search finds the largest passing grid point. The program uses exact rational arithmetic, O(n² log(steps + 1)) operations and O(n²) storage, excluding integer bit costs. When the whole grid passes the two witness fields are None.

[Horvitz and Thompson](https://doi.org/10.1080/01621459.1952.10483446) give the sampling framework. [Active Statistical Inference](https://proceedings.mlr.press/v235/zrnic24a.html) studies selection using prediction quality under an expected budget. The fixed pair calculation above follows directly from the joint inclusion law. It makes no assumption that historical error rates will recur.
