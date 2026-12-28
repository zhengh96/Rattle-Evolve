# Is a shorter measurement worth buying?

A full run returns two responses A and B along with all its intermediate readings. A cheaper run returns only a group of intermediate readings. Before fitting a sampling policy, check whether any linear combination of the cheaper readings could justify the bill. The answer can depend on the unknown ratio r in the target A − r B.

Run `python3.12 test_value.py` in this directory. This standalone example needs only the standard library. Try the synthetic example here.

~~~python
from itertools import product
from value import screen

# x and y have identical marginal distributions. Only x predicts A.
rows = [(x, 0, x, y) for x, y in product((-1, 1), repeat=2)]
good, poor = screen(rows, [(1, [0]), (1, [1])], full_cost=2)
assert good.helps_at == 0 and good.at(0) < 0
assert poor.helps_at is None
~~~

Use at least two equally weighted, aligned rows `(A, B, feature_0, ...)`. Each group specifies its entire cost and a nonempty list of distinct zero-based feature indices. Groups can overlap. Supply integers or `fractions.Fraction` values. Use positive prices in one unit. Set `low` and `high` for a closed nonnegative ratio interval. The default covers every finite nonnegative ratio. Keep the row links, charge for obtaining the joint table, and justify why its covariance would apply before acting on it.

Each result gives the constant, linear and quadratic coefficients of a gap. At r the gap equals

**partial cost × Var(A − r B) − full cost × variance explained by that group**.

A negative value permits improvement at that r. The field `helps_at` gives one exact witness or `None` for no strict improvement anywhere in the interval. If every group returns `None`, the full-only sample mean is optimal throughout the interval under the assumptions below. A witness for one r does not justify use at another. A tie allows the full-only plan. Collinear features are allowed.

## Why the sign decides

Use the supplied finite law for covariance, with all component means treated as unknown and unrestricted. Compare work times variance of fixed linear unbiased estimates of the mean of Y = A − r B at a fixed r. Samples are independent with replacement across purchases. The full purchase must include all auxiliary features for the stated price. No feature means are given for free. The comparison allows continuous sample allocation or arbitrarily large budgets.

Center the columns for the calculation. Let P be the orthogonal projection of Y on a group's columns, C the full price and c the group price. With nonnegative gap, the covariance between any linear reading Z from the group and Y has magnitude at most

`sd(Z) × sd(Y) × sqrt(c/C)`.

This holds by projection and Cauchy–Schwarz. A full reading satisfies the same inequality with c = C. Unbiasedness for all component means forces the sum of the coefficient vectors of all readings to equal the target vector, padding missing components with zeros. Evaluate each covariance against Y under the same joint law and add. The sum equals Var(Y). Cauchy–Schwarz across readings and independence then give total work times variance at least `C × Var(Y)`. Full-only sampling attains this. The bound is trivial for zero target variance.

Conversely, subtract the fitted linear combination P from each full observation and estimate its mean by pooling full and partial readings. With t additional partial samples per full sample, the product is

`(C + c t) × [Var(Y) − Var(P) t/(1+t)]`.

Its derivative at zero is the gap. A negative derivative allows a small positive rational t, achievable with enough samples. Only the slopes are used. The unknown intercept cancels. Exact orthogonalization computes the explained variance. The gap is a quadratic, so its endpoints, any interior minimum and the sign at infinity suffice.

## Scope and reuse

This is a special case of grouped linear estimation. See [Croci, Willcox and Wright, section 2](https://arxiv.org/abs/2301.07831). The check gives no guarantee for estimated population moments, data-dependent stopping, nonlinear controls, correlated purchases, a ratio estimator, fixed small budgets or other price models. If a full purchase omits a cheap channel, a negative gap may no longer imply a possible improvement. A small archive can substantially overstate predictability. Evaluate frozen choices on separate data and include acquisition and fitting costs.

To return a correction, supply a redistributable joint example, prices, a failing assertion and an independent calculation. Remove this directory to stop using it. No package installation or data download is required.
