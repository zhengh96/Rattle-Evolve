# How much can pairing before launch save?

Suppose you can coordinate the starting conditions of two experiments
but cannot coordinate what happens next. You want a low-variance estimate
of the difference in their means. Before paying for new runs, compare
the best possible variance of one paired difference with your target.

## Try a small example

```python
from fractions import Fraction as Q
from rattle_evolve.paired_variance import plan

# Each label has a probability, conditional mean and conditional variance.
left = [(Q(1, 2), -1, 1), (Q(1, 2), 1, 0)]
right = [(Q(1, 4), 2, 0), (Q(3, 4), 0, 0)]
out = plan(left, right)
assert out.independent == Q(9, 4)
assert out.minimum == Q(5, 4)
assert out.pairs == ((0, 1, Q(1, 2)), (1, 1, Q(1, 4)), (1, 0, Q(1, 4)))
```

Draw one triple according to its last entry. The first two entries are
the zero-based indices of the labels to launch. The right label at index 1
has total probability 3/4 even though its mass spans two rows. Every input
probability must be positive and each side must sum to one. Use integers
and fractions, with nonnegative conditional variances. For sample means
of independent pairs divide each variance by the number of pairs.

In this example a twofold variance reduction requires a value at most
9/8. Even the optimum misses. Pairing could still be useful at a lower
target. Include the cost of learning the plan and generating each pair
when comparing alternatives.

## Why it works

Call the two labels A and B. Given a pair, X and Y are drawn independently
with the original conditional laws for A and B respectively. Each side
sees only its own label. Let m and n be the conditional means. The law
of total variance gives

    Var(X − Y) = E Var(X | A) + E Var(Y | B) + Var(m(A) − n(B)).

The first two terms give the returned residual. The final term is the
mismatch. Its mean shift is fixed by the two marginal tables. Match
the conditional means in increasing order, splitting probability mass
if necessary. For two levels x ≤ x' and y ≤ y', replacing a crossed
match by an ordered match reduces squared loss per unit of exchanged
mass by 2(x' − x)(y' − y). Successive exchanges fill the first available
pair, then the next. This is the classical [comonotone coupling](https://doi.org/10.1214/15-STS525)
for the two means. The computation uses exact rational arithmetic.
Sorting dominates the operation count, and at most one less than the
total number of labels appears in the output.

## When to stop or use a different method

A fitted table defines a model. Good performance on that table does not
establish future savings. Preserve which information was available at
launch and use fresh independent continuations to evaluate a proposed
rule. Two independent continuations from the same condition give a
within-condition variance estimate of half their squared difference.
Use the correct launch probabilities when averaging such estimates.

The result requires all label matches to be available. If the two runs
share randomness after launch, or one run can use its partner's label,
a smaller variance can be possible. For example, let X and Y each be
uniform on ±1, with no information in A and B equal to Y. The local
rule gives variance 2. A sampler allowed to set X equal to B gets zero.
Even though the draws are deterministic given both labels in that case,
the law of X has changed conditional on the pair. Results recorded after
the experiment cannot be treated as observable launch labels.

After installation run `python -I -m rattle_evolve --check paired_variance`.
For an independent check see `tests/test_paired_variance_oracle.py`,
which enumerates both conditional draws and small atom permutations.
