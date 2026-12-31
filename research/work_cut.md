# Could changing the work values rescue a Bennett comparison?

Suppose a proposed correction can change each recorded reduced work by at most
a known amount. Can both directions still meet the desired mean acceptance
and avoid concentrating almost all the weight on one observation? Sometimes
a single rational number proves that no such correction can succeed.

Use [bar](bar.md) to check where the sampled Bennett acceptance ratio (BAR)
root lies. Use this test to exclude a family of changes to a fixed sample.
A [standard BAR estimator](https://pymbar.readthedocs.io/en/stable/other_estimators.html)
can supply an estimate on a specified pair of work lists. The question here
ranges over all lists in the stated intervals.

## Try a synthetic example

```python
from fractions import Fraction as Q
from rattle_evolve import work_cut

w = [-7, 12, 12, 12, 12]
options = dict(radius=1, mean=Q(1, 8), kish=2)
cut = work_cut.find_cut(w, w, **options)
assert cut is not None
assert work_cut.verify(w, w, cut, **options)
assert work_cut.find_cut(w, w, radius=1, mean=Q(1, 8), kish=1) is None
```

The original samples are identical in process signs. At the balanced root
zero, the first reading alone supplies more than 1/8 of the five-entry
mean. The other four entries contribute so little that the joint target is
impossible even after the allowed changes. A valid split can be zero.

## Decide which data to pass

1. Fix two **equal-size** lists. Keep repeated observations. Use dimensionless
   work in **process signs**. If both endpoint tables hold B minus A,
   negate the B-end gaps. As a sign check, constant works +6 and −6 imply
   a root of 6 and two means of 1/2. Passing +6 twice instead gives a root
   of zero and means below 0.003.
2. Specify a nonnegative maximum absolute change per work. Include all
   terms, such as the log absolute Jacobian for a change of variables
   ([Willow et al.](https://doi.org/10.1063/5.0164662)). A bound on
   average change does not suffice. A shift added to every forward work
   and subtracted from every reverse work can be absorbed in the root.
3. Choose a minimum mean strictly between zero and one and a minimum Kish
   size between one and the sample size inclusive. Use integers or standard
   Fractions. Convert a stored float with Q.from_float or use Q("0.2") for
   an exact decimal. Record the choice. The two numbers can differ.
4. Keep the lists, parameters, precision, result and costs. Recheck any cut
   using the original data. Inputs to verify have the same sign convention.
   It reruns the rational test without searching. Both functions use the
   same bound implementation. Use an independent calculation for critical
   decisions.

A verified cut rules out reaching **all** the thresholds together, even if
each work can change independently. It says nothing about added samples or
intermediate states. A finite Kish size measures concentration, with no
correction for serial dependence. Repeating a single configuration can
produce an arbitrarily large value. Do not infer equilibration or accuracy.

## How a single split works

Write σ for the logistic function. For candidate balanced root z the two
columns are σ(z−F) and σ(−z−R) using the changed forward and reverse works.
At any z ≤ c, each forward entry is at most σ(c+d−f) for its original work f
and radius d. At z ≥ c the reverse entries are at most σ(−c+d−r). Every
possible root is covered by at least one side of c.

For each side take these upper bounds and allow arbitrary reductions down to
zero. To meet a minimum mean m with n observations, total weight must reach
T = nm. Any larger total can be scaled down to T with unchanged Kish size
T² / sum of squared weights. If the upper bounds sum to less than T, the side
fails. Otherwise minimize the sum of squares at total T by clipping one common
level to the upper bounds. Moving weight from a larger entry to a smaller
one decreases the sum of squares until the two are equal or the smaller
entry hits its cap. This gives the sorted construction in the code. If even
the optimum has Kish size below the threshold, the side fails. When both
sides fail, c proves the exclusion.

Search uses floating-point guesses and at most 40 bisections by default.
Only the rational check can return a certificate. It bounds the exponentials
using the BAR module's outward Taylor and squaring routine, then rounds each
cap up to a multiple of `2**(-bits)`. The default is 64 bits. Verification cost
depends on the number and bit length of inputs and the requested precision.
Limit these for untrusted inputs.

## When to decline the shortcut

None means unresolved. Search and arithmetic limits can hide a split.
Even an ideal search can miss an impossibility because the test drops
the lower bounds. For example, use [-8, 3, 3, 3] twice with d=1, m=1/32
and minimum Kish size 2. At zero, each upper cap exceeds 1/32. At any
split at least one side has caps that large, so this method cannot exclude.

For an actual root z ≤ 0, however, each small forward weight divided by
the first is at most σ(z−2)/σ(z+7). This ratio increases with z and stays
below 0.12. The Kish size is at most (1+3×0.12)² < 2 using the first
squared weight alone in the denominator. For z ≥ 0 the reverse column
has the same obstruction. Preserve both lower and upper bounds in a
stronger calculation if this distinction matters. Return any new example
with input provenance, an independent check and the costs of both routes.
