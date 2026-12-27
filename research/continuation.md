# Which of three runs should we finish?

If the three pilots share a random preparation, see [linked pilots](grouped.md) before pooling runs. The independent-start requirement below matters even when every trajectory has its own identifier.

Suppose you will start three runs, inspect their pilot values and finish one.
Report the mean of that final reading and the other two pilots.
Does choosing the pilot farthest from their mean reduce squared error compared
with finishing a uniformly random run? Both policies pay for one continuation.

To evaluate this decision, use **four independent starts from the same law**.
Record each pilot and finish at least two starts designated before seeing any
readings. Fix the **entire set of final readings used** in advance. If you
subsequently finish extra runs based on their pilots, pass those rows with
`final=None`. If you already have three complete pairs, adding one independent pilot
is sufficient for an unbiased estimate. It need not be precise.

## Try it

```python
from fractions import Fraction
from rattle_evolve.continuation import Run, compare

rows = [Run("a", 0, 3), Run("b", 1), Run("c", 2), Run("d", 4, 1)]
assert compare(rows) == Fraction(31, 12)

def largest(values):
    top = max(values)
    return [Fraction(int(v == top), values.count(top)) for v in values]

print(compare(rows, largest))
```

Each row contains an origin ID, a pilot X and optionally its own final Y. Use
integers or Python fractions. Preserve the actual identity across measurements.
IDs only detect label collisions. A pilot must have the same distribution whether
or not the run continues. Dependence of X and Y within a pair is allowed.

The result estimates the policy's mean squared error **minus** that of uniform
choice. Negative expectations favor the policy. The reference is an independent
final reading, or an independent average with the same expectation. A single
positive observation like the synthetic example above cannot establish harm.
Use independent replication to assess precision. No physical ground truth is
assumed.

A policy receives a tuple of three exact pilots in randomized order. Return three
nonnegative rational probabilities summing to one. Use a deterministic function
of those inputs alone, fixed before the audit. The implementation integrates all
six orders and the random choice itself. It evaluates the loss of each possible
report before averaging. The default splits ties for greatest distance evenly.

## Why four starts help

Assume iid pairs with finite second moments. For candidates i = 1,2,3 let S
be their pilot mean, r_i = (Y_i − X_i)/3, p_i the choice probability and
q_i = p_i − 1/3. Against a reference T the loss difference is

    sum_i q_i [(S + r_i − T)^2 − (S − T)^2].

Each term uses only one candidate's final. Hold out one completed origin as T,
score every completed candidate in the remaining three, and multiply the partial
sum by 3/(m−1) where m is the number completed. Average over all completed
reference choices. By exchangeability each candidate term is represented with
the right weight. On a fixed four-row table, averaging over uniform choices
of m completed identities recovers the full four-row score exactly.

If T is the same three runs' final mean, the expected difference shifts by
−2 Cov(T, sum_i q_i r_i) relative to an independent target. For fair binary X and
Y = 2X the default's expected change is +1/18 against the reused mean but −1/18
against an independent reading. Even if two finals are fixed in advance,
including a third final only when its pilot equals one changes the latter
expectation to −5/54. The test suite enumerates the complete law.

## When three pairs suffice

This statement concerns unbiased estimation over **all** iid joint laws with
finite second moments. Average the rule over random candidate orders, carrying
each probability back to its original identity. For the resulting equivariant
rule, three complete pairs suffice exactly when

    q_i = h(X_i, X_j) + h(X_i, X_k),   h(a,b) = −h(b,a).

Here j and k are the other candidates. To see sufficiency, expand the loss.
In the term involving the independent target mean, multiply each h(X_i,X_j) r_i
by Y_k instead. Everything else uses only the three available pairs.

For necessity, restrict to any finite support and eliminate one probability
using the unit sum. A three-sample expectation is a polynomial of degree at
most three. Write D = sum_i q_i r_i. The only possibly higher-degree term is
−2 E[Y] E[D]. Include a second final value if necessary so E[Y] is nonconstant.
Then E[D] must have degree at most two. Take its mixed third derivative along
three mass-preserving directions. By symmetry this is six times the integral
of D against their product. Difference the first final reading at fixed pilot
and vary the other two pilots independently. The rectangular difference of
q_1(x,y,z) in y,z must vanish. Symmetry in y,z now gives
2 q_1(x,y,z) = q_1(x,y,y) + q_1(x,z,z). Set h(x,y) = q_1(x,y,y)/2.
Summing probabilities for (x,x,x) and then (x,y,y) gives antisymmetry.

For rules unchanged by translation and simultaneous sign reversal, reflecting
about the midpoint of a,b gives h(a,b) = h(b,a). Thus only uniform choice
qualifies. The default is nonuniform. Four starts are necessary for it.
Two final readings are also necessary. Fix X Bernoulli(1/4) and let Y = X B
with independent Bernoulli(t) variable B. The expected loss difference contains
a nonzero quadratic term in t, from −2 E[Y] E[D]. With only one final reading,
any estimator's expectation is at most linear in t.

This result concerns an unconditional risk difference. It gives no guarantee
for a specific batch, a nonlinear pooled estimator, a policy tuned on the audit
data or a different preparation. Include the cost of creating independent starts
when pricing this design.

See [Efron on covariance penalties](https://doi.org/10.1198/016214504000000692)
and [Kimpara et al., Appendix A.3 on estimability](https://proceedings.mlr.press/v202/kimpara23a.html).
Run `python -I -m rattle_evolve --check continuation` after installation.
The full synthetic tests in `tests/test_continuation.py` cover the reversal,
ties, missing final values and order-dependent decisions.
