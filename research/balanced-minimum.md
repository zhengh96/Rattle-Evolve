# Where can the minimum of a balanced logistic sum occur?

## Statement

Let n≥2 and let K be an integer strictly between 0 and n. For n independently variable finite log odds costs w in a closed bounded box, choose d so that

    p_i = 1/(1+exp(w_i−d)),     Σ p_i = K.

Let a_i be constants with max a_i − min a_i ≤ 2. Every global minimizer of

    F = Σ [4p_i(1−p_i) + a_i p_i]

is a corner of the box. More precisely, on each nonconstant coordinate line every interior stationary point is a strict local maximum. This holds even if almost all probabilities are extremely close to zero or one. Adding constants does not change the conclusion. For a coefficient ρ>0 in place of 4, require the spread of a to be at most ρ/2 by rescaling. The theorem does not give a polynomial-time algorithm or a statement about maxima.

## Using the solver

Call `rattle_evolve.profile_box.minimize(costs, mass, linear=None, *, bits=80, max_corners=4096)`. Supply a sequence of closed positive intervals for c_i=exp(w_i), an integer K, and optionally one coefficient per item. Use exact integers or fractions. A positive lower bound for the minimum proves positivity throughout the box. A negative upper bound implies that some choice gives a negative value. An interval spanning zero leaves the sign unresolved.

The input costs are already exponentiated. If an outer box is substituted for uncertain inputs, a lower bound survives enlargement of the feasible region. A computed feasible upper bound for the enlargement need not come from the original region. For two-sided bounds, use an inner feasible box as well or directly verify a feasible point.

The implementation encloses the common positive root x=exp(d) by bisection, starting from the smallest and largest c times K/(n−K). At each trial it computes all probabilities rounded down to multiples of 2^−bits. When the residual lies within n grid units, every coordinate at the root differs by at most n units from its exact trial value because all change in the same direction. Otherwise the signs shrink the bracket. The iteration cap leaves relative width below one grid unit. Since the derivative with respect to log x is at most 1/4, either stopping rule permits outward bounds.

For a box, bound x via the two systems with all costs at their respective low and high endpoints. Evaluate individual probabilities using the opposite cost extremes. With z_i=p_i(1−p_i), the derivative with respect to w_i is z_i times the difference between the z-weighted mean slope and the local slope 4−8p_i+a_i. Strict interval signs fix monotone coordinates. For remaining free coordinates, enumerate the corners if the budget permits. Each scalar quadratic is concave on a probability interval, so its minimum is at an endpoint. An upper bound adds separate upper bounds for the quadratic and linear terms. If enumeration would exceed the limit, the solver bounds the whole remaining box below, evaluates one feasible corner above and returns `complete=False`. It never treats an incumbent value as a lower bound.

The number of corners can be exponential. Two reductions matter for reuse.

1. Sort the costs increasingly with indices starting at one. Intersect the root bracket with [c_K/n, n c_(K+1)]. At the left endpoint the last n−K+1 probabilities are at most 1/(n+1) and the others at most one, so the sum is below K. At the right endpoint the first K+1 probabilities are at least n/(n+1), and their sum alone exceeds K. Thus one extreme tail cost need not force thousands of extra bisections.
2. If the remaining m free intervals can be sorted with each upper endpoint at most the next lower endpoint and all m linear coefficients equal, test only m+1 corners. The first j costs take their lower endpoint and all others their upper, for j from zero to m. At a minimizing lower endpoint the derivative with respect to log cost must be strictly positive. At an upper endpoint it must be strictly negative. Equality is ruled out by strict negative curvature at stationary points, including one-sided endpoints. By the weighted slope formula above, an entry chosen low must have a smaller slope, hence a larger probability and smaller cost than any entry chosen high. This excludes a high choice before a low choice, including ties. The argument applies after monotone elimination and does not need a global separation between fixed entries. It came from an independent researcher's alternative proof for the unweighted information objective.

The budget caps enumerated corners, not the bit complexity of large rational input, the number of monotonicity passes, or total time. The proof is mathematical and the checks use exact Python arithmetic. This is not a formal logic kernel.

### A numerical failure worth retaining

With four costs fixed at one and twelve further costs independently in [10^30, 10^75] at mass two, a tiny probability rounded to the grid gives little information about that coordinate after changing its cost by 45 orders of magnitude. Inverting each probability bound only for its own coordinate left all twelve tails unresolved at a two-corner budget. Instead, at the all-low root take the maximum of c_i l_i/(1−l_i) over lower probability bounds. At the all-high root take the minimum of c_i h_i/(1−h_i) over upper bounds below one, using the original root upper bound if none qualify. These bounds apply to the common x. Reapplying them to every coordinate resolves all twelve signs on this example. The regression checks full coverage, not just a narrow objective interval.

## Proof

Center the coefficients in [−1,1]. This shifts the objective by a constant since the sum of probabilities is fixed. Existence, uniqueness and smooth dependence of d follow from strict monotonicity with positive derivative and limiting sums 0 and n. Vary a single free coordinate. Let t be its probability and denote the others by q_i. Put

    V_i=q_i(1−q_i),   S=ΣV_i,   B=ΣV_i²,   r_i=V_i/S,   μ=Σr_i q_i.

All sums from here through the proof excluding the distinguished term run over the other n−1 coordinates. If z=t(1−t), implicit differentiation gives ∂d/∂w_j=z/(S+z) and ∂t/∂w_j=−zS/(S+z)<0. Thus t is a valid parameter. Derivatives with respect to t satisfy

    q_i′=−r_i,    q_i″=−2r_i(q_i−μ)/S.

At a stationary point, 8(t−μ)=a_j−E_r[a], so |t−μ|≤1/4. Suppose the second derivative of F is nonnegative there. Direct differentiation gives

    F″=−8−8B/S²+(16 Var_r(q)−2 Cov_r(a,q))/S.

Using Var_r(q)=μ(1−μ)−B/S and |Cov_r(a,q)|≤1/2 by the ranges,

    S+3B/S ≤ 2μ(1−μ)−Cov_r(a,q)/4 ≤ 5/8.

In particular S≤5/8, and B≤S(5/8−S)/3≤25/768<(3/16)². Hence each b_i=min(q_i,1−q_i)<1/4, with no ties at 1/2.

Define h(q)=3q²−2q³=q−q(1−q)(1−2q). Write M for the number of other q above 1/2. Taking complements of all probabilities and negating all coefficients replaces K by n−K and M by n−1−M. It leaves F unchanged up to a constant, including the signs of second derivatives. The two integer values of K−M add to one, so choose the orientation with K−M≤0. This is where integrality matters. Since h(1−q)=1−h(q),

    R = t+S(1−2μ) = K−Σh(q_i) ≤ Σ_{q_i>1/2} h(b_i).

For b in [0,1/4], (3−2b)/(1−b)² is increasing and at most 40/9. On the high side h(b)≤(40/9)V² and h(b)≤(10/9)Vq. Thus

    1−2μ ≤ R/S ≤ min{(40/27)(5/8−S), (10/9)μ}.

This implies μ≥9/28. From t≥μ−1/4 it follows that R/S≥1−1/(4S)+(1/S−2)μ.

* If S≤1/2, the latter is at least 5/14+1/(14S). This strictly exceeds (40/27)(5/8−S), since 40S/27+1/(14S)≥2√(40/378)>25/27−5/14.
* If 1/2≤S≤5/8, use μ≤1. The lower bound is at least −1+3/(4S)≥1/5, while the upper bound is at most 5/27.

Both cases contradict F″≥0. Every interior stationary point along the line is a strict maximum. A minimizer exists by compactness and cannot be interior in any free coordinate. This proves the claim for all integers K in range.

## Why fractional mass needs a different argument

Write c_i=exp(w_i) and x=exp(d), so p_i=x/(x+c_i). Take K=3/2, three entries, zero linear coefficients and costs c=(99,1/99,c₃) with c₃ in [19505/41386,41386/19505]. At the endpoints x is 1/2 and 2 respectively, with the same objective 443060149/403969801. At c₃=x=1 the objective is 1349/1250, strictly smaller. Thus a corner-only lower bound can be false. The rational calculations are executable. Repeated states sharing an adjustable parameter, nonunit weights, or coefficients chosen after seeing the probabilities require separate arguments.

Duplicating each entry twice while tying the two copies of c₃ gives an integer K=3 and doubles the objective. The counterexample survives. Identical independent intervals and tied parameters encode different problems.
