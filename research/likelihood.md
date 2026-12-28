# Can excellent fits disagree about a missing region?

Run `python -m rattle_evolve --check likelihood` after installation. This small exact calculation tests a reason to stop refining a fit. Two alternative models can have the same point probabilities on every observed atom in every layer, both almost maximizing likelihood, and still disagree about the effect of discarding a region. If the construction succeeds, investigate what evidence could exclude one model. Failure to construct such a pair leaves the question open.

## Try a synthetic decision

```python
from fractions import Fraction as F
from rattle_evolve.likelihood import compare

r = compare(
    bias=[(1, F(1, 3)), (1, 3)],
    weights=[(999999999, 1), (999999, 1)],
    omitted=[False, True],
    new_bias=(1, 1), new_weights=(999999999, 1), odds=F(1, 10000),
)
assert r.fit_gap == 0
assert r.total_gap == F(1, 5000)
assert r.trial_tv < F(1, 10000)
assert r.uniform_spread < 2 < 250 < r.fixed_spread
```

The decision here is whether the largest relative retention ratio exceeds two. In one model an unobserved contribution goes mostly to the common endpoint. In the other it also goes to the rare endpoint. A small change in absolute mass can matter to a ratio with a small denominator.

## Data contract

Take M = nT independent observations with T from each of n layers. Layer l gives atom x probability P(x) a_l(x) / Z_l, with Z_l the mean of the bias under the unknown base probability P. The first layer has bias one. Supply one row per occurrence with its positive biases for **every** layer, its positive endpoint responses and a fixed boolean omission flag. Normalize responses within each row, as the function does. Repeated occurrences of the same atom must have identical attributes. The function cannot infer identities, actual sampling counts, independence, or a valid omission rule. Row order is immaterial. The layer of origin contributes a constant to log likelihood differences when held fixed.

Use exact Python integers or Fractions. The implementation targets small problems. Scaling a nonreference bias column by a positive constant throughout, including `new_bias`, preserves its law and can improve the numerical bound by bringing column totals closer to balance. It also changes the constructed candidate. Report the actual table used.

Assume **new**, individually distinguishable retained atoms, distinct from every observed atom, exist for each cyclic rotation of the normalized `new_weights`. Their bias vectors must all equal `new_bias`. Their inputs can resemble a measured row but their identities must remain distinguishable at the observation resolution. Positive `odds` is added mass relative to the original total of one, before renormalization. Neither physical access to these atoms nor invariance under rotation follows from the arrays. If labels cannot rotate in the scientific model, this test cannot rule out a unique physical answer.

For endpoint j define r_j as the mean retained response (zero inside the omitted region) divided by its full mean under the chosen base. The function returns max r_j / min r_j for two additions, all mass in the given orientation and uniform mass on the orbit. Its log is the largest absolute pairwise change in log means. Multiplication by the relevant energy scale converts a log ratio to energy units only where appropriate.

## Why the bounds cover all competing fits

The setup comes from [biased sampling](https://faculty.washington.edu/jonw/JAW-papers/jaw-gill-vardi-88AS.pdf) and [multistate normalization](https://arxiv.org/abs/0801.1426). This check uses a finite inequality and makes no asymptotic approximation.

For occurrence i write h_i = Σ_l a_il, p_il = a_il/h_i and S_l = Σ_i p_il. Assign trial mass q_i = 1/(h_i S_1), adding occurrence masses for repeated atoms. Then Z_l(q) = S_l/S_1. For any competing distribution define u_i = P(x_i)/q(x_i), using aggregate atom masses. A zero fitted probability for an observed atom gives zero likelihood. Unobserved atoms only increase the competing normalizers. Thus its total log likelihood gain over q is at most

    Σ_i log u_i − T Σ_l log(Σ_i p_il u_i / S_l).

For any matrix W with nonnegative entries, row sums one and column sums T, apply Jensen's inequality to each logarithm with weights W_il/T. The log u terms cancel. The gain is bounded above by

    Σ_il W_il log(W_il/p_il) + T Σ_l log(S_l/T).

The second sum is nonpositive by the arithmetic mean bound. If d = max_l (S_l − T) vanishes, take W = p. Otherwise put e = d/(T+d), k_l = (T+d−S_l)/(nd). Each row W_i = (1−e)p_i + e k has the required margins. Convexity of relative entropy bounds the first sum by e M max log(1/p_il). For exact rational arithmetic, the code upper bounds log x for x ≥ 1 by 0.7 times the difference in bit lengths of numerator and denominator plus 0.7. This gives `fit_gap`, an upper bound in natural log units on the entire trial.

For either addition write b_l = odds × new_bias_l / Z_l(q). Old atom probabilities at layer l are multiplied by 1/(1+b_l). This costs exactly T Σ_l log(1+b_l) in log likelihood, bounded by T Σ_l b_l. Adding this upper bound to `fit_gap` gives `total_gap`. The alternatives have identical old atom probabilities.

For K distinct new atoms, one draw from the uniform mixture in layer l lands outside the fixed model's support with probability v_l = (1−1/K)b_l/(1+b_l). On the common support, the fixed model assigns at least as much probability to every sequence. Hence the exact total variation distance `trial_tv` is the probability that the mixture ever leaves that support, 1 − (Π_l (1−v_l))^T. The numerator and denominator can grow with T.

These are deterministic statements for the supplied table and model family. Data-dependent selection of a pair does not give a confidence level for a population or an error guarantee on future data. Check directly whether a new observation can distinguish endpoint labels. Repeatedly measuring just the invariant bias vector has the same distribution in the two models.

## Return a change

Keep the old example and add a counterexample or tighter independently checked bound. Include the evidence for orbit feasibility, the choice that changed and the cost of verification. Use original or redistributable synthetic records. A consumer can revert to the previous package and stop calling this pure function without migrating data.
