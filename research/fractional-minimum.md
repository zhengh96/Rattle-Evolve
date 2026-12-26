# A sharp ratio condition for nonintegral totals

The [integer result](balanced-minimum.md) has a counterexample at total 3/2. A researcher testing the executable returned a sufficient condition that does not require integer mass. The implementation here combines that argument with common-root enclosures and ordered endpoint selection. It uses the same **4I** scale as the integer API, with I the sum of the individual Bernoulli variances. No priority claim is made.

## Scope and use

For n≥2, choose positive costs independently in closed finite intervals. Refit x>0 at each cost vector so that p_i=x/(x+c_i) sum to a prescribed K strictly between 0 and n. There is a unique such x by strict monotonicity. For each adjustable j, let R be the largest possible ratio between two distinct other costs. Use R=1 if there is only one other cost.

Maximize upper_h/lower_i over distinct h,i outside j. It suffices to retain the three largest upper and three smallest lower endpoints. Holding one extremum fixed excludes at most two indices for the other. Starting with a maximizing pair, replace the upper and then the lower by qualifying entries from those lists without decreasing the ratio. For intervals [1,64], [8,9], [8,8], dividing 64 by 1 would combine incompatible settings. The two required ratios are 9/8 and 8.

If R+1/R ≤ 62 for each adjustable j, some corner minimizes I for every K. The constant cannot increase in a uniform guarantee over all n and K. This does not decide individual boxes outside the condition.

Call `minimize_fractional(costs, mass, *, bits=80, max_corners=4096)`. Costs and mass must be integers or fractions. The linear term is excluded. For integral mass the integer theorem applies at any ratio. Nonintegral mass outside the condition raises ValueError. Review both `complete` and the interval width. An outer approximation of the box only certifies a lower bound on the original minimum. For fixed points the condition is vacuous. A nonintegral root search uses the extreme-cost bracket without integer rank bounds.

## Curvature

Hold all costs except j fixed, and parameterize by t=p_j. Write q_i for the other probabilities, v_i=q_i(1−q_i), S=Σv_i, B=Σv_i², r_i=v_i/S and μ=Σr_i q_i. With respect to log c_j the derivative of t is −t(1−t)S/(S+t(1−t)), strictly negative. Differentiating the balance condition with respect to t gives q_i′=−r_i. Then r_i′=2r_i(q_i−μ)/S. Consequently

    I′ = 2(μ−t)
    I″/2 = −1−B/S²+2 Var_r(q)/S.

The equal-q case has strictly negative curvature. Otherwise let l and u be the extreme q values, Δ=u−l and g=√(l(1−l)u(1−u)). The two extreme terms alone give S≥2g and B≥2g². Thus S+B/S≥S+2g²/S≥3g by monotonicity for S≥2g.

Let s² be the actual ratio of largest to smallest other cost. The odds of u and l differ by that factor. Substitution gives Δ/g=s−1/s. Writing y=l/(1−l), the difference (s²−1)y/((1+y)(1+s²y)) is largest at y=1/s. Hence Δ≤(s−1)/(s+1). Bounding weighted variance by the second moment around the interval midpoint gives

    2 Var_r(q) ≤ Δ²/2 ≤ g(s+1/s−2)/2 ≤ 3g ≤ S+B/S.

Here (s+1/s)²≤R+1/R+2≤64. Thus I is concave in this one probability. Move to a no-worse endpoint on each axis in succession to reach a corner. For rational cost bounds the nontrivial equality R+1/R=62 is impossible because its roots are irrational. Curvature is then strictly negative. This justifies the same one-sided derivative argument for sorted corners as in the integer calculation.

## Why the constant is sharp

Take K=3/2, costs s, 1/s, c and vary only c around one. At c=x=1 the other probabilities are symmetric, t=μ=1/2 and S+B/S=3g. Both variance and spread inequalities through g(s+1/s−2)/2 attain equality. For s>4+√15 this stationary point has positive second derivative, so both endpoints of any sufficiently small surrounding interval are worse. Taking s arbitrarily close to the threshold proves sharpness. At s=8, c from 31/52 to 52/31, both endpoint **unscaled** I values exceed the center by 2/99225. The tests derive the endpoints using x=3/4 and its reciprocal.

A trial implementation exposed a separate arithmetic trap. In Python, max(costs)*K/(n−K) can enter binary floating point if both costs and K arrive as integers. A rounded trial sum can then equal the target at a false root. All costs in this package are converted to exact fractions before root bracketing. Numerical containment tests and algebraic derivations do not constitute a formal proof of this program.
