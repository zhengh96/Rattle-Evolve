# Can separate archives answer a new selection question?

Five runs share a preparation. Each has a pilot reading X and would have a
final reading Y if completed. Draw a uniform triple, complete the runs with
the lowest and highest pilots in it and break ties in random order. Replace
the two pilots by their final values and report the mean of all five readings.
Does this reduce expected squared error against a fresh independent Y,
compared with completing a uniform pair?

**Two archives can suffice.** One must link four pilots and one of their
finals. The other must link three pilots and two of their finals. The two
archives can come from different groups drawn from the same population.
They need no common identifiers. One archive containing four pilots and
two finals provides both required distributions.

## Try the decision before buying more data

```python
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from rattle_evolve.mixed import Plan

def extremes(xs):
    counts = Counter()
    for triple in permutations(range(len(xs)), 3):
        i, _, j = sorted(triple, key=xs.__getitem__)
        counts[tuple(sorted((i, j)))] += 1
    return {a: F(n, counts.total()) for a, n in counts.items()}

plan = Plan([0, 1], 5, 2, extremes)
assert plan.widths == (4, 3)
assert plan.covers([(4, 1), (3, 2)])
assert not plan.covers([(5, 1), (2, 2)])
assert plan.covers([(4, 2)])

first = plan.single(x=1, y=2, peers=[0, 0, 1], target=0)
second = plan.pair(first=(1, 2), second=(1, 2), peers=[0])
```

Use a fresh independent target for the first score.
Average the single scores in one archive and the pair scores in the other.
Add the two means. Negative favors the proposed rule. Two individual scores
do not establish the sign. The order of the two widths matters. Each input
to covers is a pair (number of linked pilots, number of those with finals).
Assign complete roles before observing the pilots. Selecting those roles by
the rule under study can bias the audit.

## Assumptions

* Each group draws a latent law and then independent, identically distributed
  (X,Y) pairs from it. All archives, deployment and the fresh reference use
  the same mixture of laws. All readings have finite population second moments.
* The rule selects exactly s distinct runs out of k, with \(2\le s<k\).
  Reordering the pilots must just reorder the distribution of the selected
  labels. Use a fixed pure function returning an ordinary dictionary keyed by
  sorted tuples of distinct zero-based indices, with integer or Fraction
  probabilities. Missing actions have probability zero. Inputs use a small
  finite alphabet of distinct integers or fractions. Construction enumerates
  all ordered pilot tuples and all actions. This can be expensive.
* At least one pilot configuration changes some individual's inclusion
  probability from s/k. Rules that only change joint selection are rejected.
  For one completion use [the single-run method](grouped.md).
* This is a population identification result. It assumes access to the
  specified joint laws. Even perfect knowledge of every pilot-only law is
  allowed. A finite sample, a biased reference or a changed population can
  still lead to the wrong choice.

## Why two complete records can be insufficient

Let a group draw a Bernoulli pilot probability p of 1/4 or 3/4 with
probabilities 9/10 and 1/10. Zero pilots finish at zero. For a pilot of one,
the final is zero or two with equal probabilities. In population L the coin
is shared within a group at p=1/4 and drawn separately at p=3/4. In population
H the roles are reversed. Include any shared coin in the latent law.

All pilot laws agree, as does one final with any number of pilots. In two
complete records, only two ones can reveal sharing. Their shared probability
mass is identical, since \( (9/10)(1/4)^2=(1/10)(3/4)^2=9/160 \).
Yet the loss differences are −3/8000 and +3/1600. The third pilot reveals
information about which groups share their coins. The installed
[test](../tests/test_mixed.py) checks the observation laws and evaluates
both decisions directly.

## General criterion

Let \(q_i\) be the difference from uniform of the probability of including
all of the first i labels, conditional on the pilot tuple, for i=1,2. Fix
those i pilot values and expand in the remaining slots around a common
anchor as in [the one-completion proof](grouped.md). Let \(d_i\) be the
highest nonzero interaction order over all fixed values. The second
contrast cannot vanish identically, since summing pair contrasts over
partners of label 1 gives \((s-1)q_1\).

Define \(t_1=\min(k,d_1+2)\) and \(t_2=d_2+2\). For **all** admissible
mixtures, the sign is identified exactly when some archive contains
\((t_1,1)\) and some archive contains \((t_2,2)\) as marginals. In the
example \(d_1=2,d_2=1\). Other rules can have \(t_2>t_1\).

### Sufficiency

Let \(Z_i=Y_i-X_i,\ S=\sum_i X_i,\ \mu=E[Y]\). Expanding the actual
random report's square and using exchangeability gives

\[
k\Delta=E[q_1\{Z_1^2+2Z_1(S-k\mu)\}]+(k-1)E[q_2Z_1Z_2].
\]

Selecting one uniformly from the chosen set gives a legal one-run rule
with contrast \(q_1/s\). Its score times s recovers the first term divided
by k. For the second term, keep the first two complete records and
\(t_2-2\) other pilots. For each order j sum its anchored terms on those
peers and multiply by \(\binom{k-2}j/\binom{t_2-2}j\). This gives the
same expectation as using every peer, by exchangeability. No term
requires linking the two archives.

### Necessity

The following two constructions first produce **different** values.
A final common mixture component makes them strictly opposite in sign.

If no archive provides the first marginal, all records containing a final
have width below \(t_1\). Use the finite-difference construction for the
one-run rule above. It matches even the complete joint laws through
width \(t_1-1\). It changes the first term. The pair term agrees because
it depends on products of two conditional increment means, which are
either both zero or both negated. In both populations \(E[q_1 Z_1]=0\).
For the mean perturbation this follows because the averaged contrast
times the distinguished pilot probability has degree \(d_1+1<t_1\).
For the variance perturbation each mean is zero.

If no archive provides the second marginal, observations with two or
more finals have width below \(t_2\). Write U for a group's pilot
probability vector and \(Q_{xy}(U)\) for the expected pair contrast at
fixed pilots x,y, averaging over the remaining draws from U. For some
real vector h in the unit cube the polynomial

\[
G(U)=\sum_{x,y}U_xU_y Q_{xy}(U)h_xh_y
\]

has degree exactly \(t_2\) on the simplex. Indeed, symmetry gives a
degree-\(d_2\) polynomial for some pair by the anchored expansion.
Multiplication by its two nonconstant pilot coordinates raises the
degree by two. Its coefficient in h occurs once for a diagonal pair or
twice with the same sign for a distinct pair. A nonzero polynomial cannot
vanish throughout the cube.

Take \(t_2+1\) equally spaced interior points on a line retaining that
degree, with binomial weights \(\binom{t_2}j/2^{t_2}\). In active groups
draw a single fair sign H for the group. Given H and the pilots, draw
increments independently in \(\{-1,1\}\) with means \(Hh_x\) for pilot x.
In inactive groups use independent fair increments. Activate even j in
one population and odd j in the other. All pilot laws and one final with
any pilots agree. At width r the difference of any record probabilities
is a binomially weighted alternating sum of a polynomial of degree at most
r in U, so it vanishes below \(t_2\). The first term is zero in both
populations. The pair term differs by a nonzero multiple of the
\(t_2\)-th difference of G. Again \(E[q_1 Z_1]=0\).

Finally, in either construction, mix each population equally with the
same additional component. For some full-support pilot vector, the
expected first contrasts conditional on a pilot have both signs. At
least one is nonzero by the anchored polynomial argument, and their
weighted sum vanishes. Set all increment means to zero and put variance
only on a pilot with the desired sign. Scaling this variance realizes
any desired loss difference. Choose the negative midpoint of the two
original differences. The common component preserves every observation
equality, and changing the reference mean has no effect since
\(E[q_1 Z_1]=0\) throughout. The resulting differences are nonzero
opposites.

[Statistical matching](https://doi.org/10.1016/j.csda.2016.06.005)
illustrates the broader difficulty of identifying a joint distribution
from separate observations. Here only a specific decision must be
identified. The proof uses its particular replacement rule and squared loss.
