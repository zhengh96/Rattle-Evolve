# Would seeing every rejected row rescue an estimator?

A method that returns only an acceptance bit may discard useful information. This check gives the estimator **all** rows and their known scores, including rows it later rejects. It can rule out a hard sampling budget in a specified uncertainty model. It does not need a model for the rejection rule.

## Check what remains unknown

In each of two phases, row $i$ has an unknown positive base mass $m_i$ and two known positive factors $u_i,v_i$. The probabilities $P_i\propto m_i u_i$ and $Q_i\propto m_i v_i$ in a **nominal** fit describe the design. Define $L=\log(\sum m_i v_i/\sum m_i u_i)$. Estimate $L_{\rm left}-L_{\rm right}$ to absolute tolerance in natural log units. Divide an energy tolerance by the positive energy scale before calling.

Each request selects a phase and an endpoint using any previous observations. Conditional on that choice and the past it returns a fresh draw from that source. The estimator may keep the row identity, every known factor and all its own randomization. Extra requests can draw a row proportional to the current phase's base masses times **any** chosen nonnegative weights with positive total mass. The rule for choosing the weights must be the same at identical histories. Both phases count toward one shared extra allowance.

The estimator can even know the nominal fit and both candidate worlds below. It must succeed in **each** world by the deadline. Check that both are possible under all prior information. With a known measure and complete table the ratio can be summed directly. If a fixed balance constraint identifies the masses it can also invalidate this experiment. Side information about the true world, including hidden sampler seeds, extra scores depending on unknown masses, paths, timings or correlated draws needs a separate analysis.

## What to save

Take the same row order for the two normalized nominal columns in a phase. Let

$$
w_i=(Q_i-P_i)/(P_i+Q_i),\qquad H=\sum_i 2P_iQ_i/(P_i+Q_i),\qquad J_D=\sum_i D_i(1-w_i^2).
$$

Check $J_P+J_Q=2H$. Pass a pair $(h,j)$ per phase with $H\le h$ and $0\le j\le\min(J_P,J_Q)$. Use zero for a missing lower bound. Avoid subtracting nearly equal numbers in $1-w^2$ by computing $4PQ/(P+Q)^2$ with scaled probabilities. Use outward bounds including any uncertainty required by the decision. A point estimate from past samples alone is no such guarantee. Keep the source definition, normalizations and assumptions with the numbers.

For a synthetic example, take $P=(199,1)/200$ and $Q=(1,199)/200$ in each phase. Then $H=J_P=J_Q=0.0199$. The following inputs deliberately round outward.

~~~python
from fractions import Fraction as Q
from rattle_evolve.row_access import audit

pair = (Q(1,50), Q(1,60))
bounds = audit(pair, pair, tilt=Q(1,10), tolerance=Q(2,5), per_phase=100)
assert bounds.endpoint_per_phase == 3436
assert bounds.extra_total == 155
~~~

The first number is a lower bound on the **common cap** if only endpoint draws are allowed. Giving each phase a cap below 3436 cannot suffice. There is no separate lower bound of 3436 on the actual number drawn from each phase. The second number answers a different question. If up to 100 endpoint draws are available **in each phase**, at least 155 extra draws in total are necessary under this check. With both lower bounds $j$ replaced by zero the corresponding floors are 1994 and 151. A smaller floor can reflect a coarser record. No output guarantees that a method exists. A zero extra floor is inconclusive.

## Two alternatives and a finite test

For each phase $E_P w=-(1-H)$ and $E_Q w=1-H$. Multiply the nominal base masses by $1\pm t w/(1-H)$ in the left phase, and use the opposite sign on the right. Choose $0<t<1-h$ in both phases to preserve positivity. Renormalizing all masses in a phase by one constant changes nothing. The contrast in each world shifts from nominal by $\pm4\operatorname{atanh}(t)$. The implementation requires tolerance below $4(t+t^3/3)$, a sufficient check that the two success intervals are disjoint.

The affinity of two laws is $\rho=\sum_i\sqrt{p_i q_i}$. For a draw from nominal endpoint $D$, its value between the two worlds is

$$
\rho_D = \frac{E_D\sqrt{1-(tw/(1-H))^2}}{\sqrt{1-t^2}}.
$$

Put $b=1-(t/(1-h))^2$. The chord under the concave function $\sqrt{1-(1-b)x}$ for $0\le x\le1$ gives a squared affinity lower bound
$a=[\sqrt b+(1-\sqrt b)j]^2/(1-t^2)$.
For an extra request the numerator is at least $\sqrt b$ and the denominator is at most one, so use $b$. These bounds are valid for any fixed history. Choices made using the same history have the same conditional rule under both hypotheses.

Write $a_L,a_R,b_L,b_R$ for the bounds from the phases. With endpoint cap $n$ per phase and at most $k$ extra requests, the squared affinity of the entire record is at least

$$
(a_La_R)^n \min(b_L,b_R)^k.
$$

To see this, condition on the first action and row. Apply the product bound for the remaining allowances to each continuation, then sum the geometric means of the first row probabilities. Randomized actions mix these lower bounds. A stop has continuation affinity one, so the argument covers early stops and partial use of either allowance. Arbitrary postprocessing of the record cannot improve discrimination.

An estimator with error probability at most $\alpha<1/2$ in both worlds yields a binary test, since the success intervals are disjoint. Total variation must be at least $1-2\alpha$. Cauchy–Schwarz on the sum and difference of square roots bounds total variation above by $\sqrt{1-\rho^2}$. Thus the displayed product **strictly above** $4\alpha(1-\alpha)$ rules out that budget. The routine uses integer square roots and rounds powers down on a $10^{-36}$ grid. This can weaken the result for extremely small overlaps. It makes no asymptotic or physical-time extrapolation.

## Limits and related methods

Revealing the sampler's own uniform random variate can violate the information bound. For two independent Bernoulli draws at probability 1/4 or 3/4, TV is 1/2. If the sampler also reports each uniform input before thresholding, at least one result uniquely identifies the world with probability 3/4. The algorithm's own later accept or reject randomization does not have this effect.

[Hahn and Then](https://arxiv.org/abs/0904.0625) study weighted overlap and estimator error in Bennett sampling. [Harris and Kolmogorov, Section 8](https://arxiv.org/abs/2007.10824) use perturbed base weights and complete adaptive transcripts for lower bounds in Gibbs sampling. Here the assumptions and finite constants are derived above for the two-phase experiment. See the [synthetic tests](../tests/test_row_access.py) and run `python -m rattle_evolve --check row_access` from a reviewed installation.
