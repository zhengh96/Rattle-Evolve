# Which pilot records must stay linked?

For two or more completions, see [the separate archive test](mixed.md).

Three runs start from the same random preparation. Each has a short reading X
and would have a final reading Y if completed. You can finish one run.
Replace its pilot by its final value and report the mean of the three readings.
Does choosing the pilot farthest from their mean beat choosing uniformly?

**Even every pair distribution can miss the answer.** In this setting keep
the three pilots together, associate one final reading with its pilot, and
obtain a reference from another independent preparation. For any fixed
nonuniform rule on three pilots this is the minimum linkage in the model
below. If the candidates themselves come from independent preparations,
use [the independent-start design](continuation.md).

## Check it

```python
from fractions import Fraction as F
from rattle_evolve.grouped import Policy, verify

def farthest(xs):
    distances = [abs(len(xs) * x - sum(xs)) for x in xs]
    d = max(distances)
    return tuple(F(int(z == d), distances.count(d)) for z in distances)

plan = Policy([0, 1], 3, farthest)
assert plan.width == 3
left, right = plan.witness()
losses = verify(3, farthest, left, right, plan.width)
assert losses[0] * losses[1] < 0

one_contribution = plan.value(x=0, y=1, peers=(1, 1), target=0)
```

Use a small finite alphabet of distinct integers or Python fractions. The
policy takes an ordered tuple of k pilots and returns k exact probabilities.
Fix it before collecting records. Its probabilities must follow the candidates
under every permutation, including ties. The compiler evaluates every ordered
tuple, freezes that table and checks it. Use a pure deterministic callback.
Cost is exponential in k. Unexpected pilot values require a new design.
Binning a continuous measurement changes the decision problem if the original
values enter the report or the policy.

## What is identified?

A preparation draws a latent probability law. Runs in that group are independent
and identically distributed **conditional on the law**. The law may vary
arbitrarily between groups. Use the same mixture for deployment and evaluation.
A reference T is one terminal reading from a fresh, independently drawn group.
All readings have finite second moments. We compare expected squared losses
of the actual random choices. A negative difference favors the policy.

Suppose we know the joint distribution of any number of pilot-only records
from one group. Separately, we know the joint distribution of r complete
records from one group. We cannot link the two sources. The width is the
least r that determines the sign for every admissible mixture. A uniform
rule has zero difference and width zero.

For positive width, one complete record and width minus one additional pilots
from the **same** group suffice. Assign all these roles before seeing outcomes.
Average the returned contributions over independent groups, each with an
independent target. A single value can have high variance. This calculation
neither estimates equilibrium bias nor guarantees a reliable sign at a given
sample budget. Changing the report, using informative stopping, or selecting
which outcomes to log from the pilots requires a different argument.

## A small counterexample

A group draws a success probability from 1/4, 1/2 and 3/4 with probabilities
3/7, 3/7 and 1/7. Each pilot is Bernoulli with this probability. Within that
group set Y to (7/3) times the pilot times a binary flag. The flags in order
are (1,0,1) in population A and (0,1,0) in population B. Every pilot-only
law agrees, as does the joint law of two complete records. With the rule
above the loss differences are +1/378 and −1/504 respectively.
The independent evaluator checks these fractions in the installed tests.
Observing the latent class itself could distinguish the populations.

## Why this is the minimum

Write \(q_i=p_i-1/k\), \(Z=Y_1-X_1\), and \(\mu=E[T]\). By exchangeability
the expected difference is

\[
 \Delta=\frac1k E\{q_1[Z^2+2 Z(\textstyle\sum_i X_i-k\mu)]\}.
\]

Fix the first pilot x. Expand q in the remaining n=k−1 slots around a fixed
anchor a. For a subset J the coefficient function is q evaluated with those
peers present and the rest at a, minus all proper subset terms. It vanishes
when any argument in J equals a. Let d be the largest subset size with a
nonzero term across all x. A nonuniform rule has d at least one, since
probabilities depending only on each candidate's own value would have
to be uniform on every constant tuple.

The threshold is \(t=\min(k,d+2)\). For sufficiency, both q and q times the
sum of pilots use at most t−1 peers in each term. To estimate an order-j
sum from t−1 peer pilots, sum the terms on their j-subsets and multiply
by \(\binom{n}{j}/\binom{t-1}{j}\). Conditional independence gives the
correct expectation. Substitute an independent T for the unknown mean.
This is the calculation in `value`.

For necessity write U for the pilot probability vector in one group, m for
its mean and \(Q_x(U)\) for the expectation of q over n peers with the first
pilot fixed at x. In coordinates \(u_j\) off the anchor, its degree is the
largest nonzero interaction order for x. Indeed, integrating an order-j
term gives a homogeneous degree-j polynomial in these coordinates, and
symmetry makes coefficients for equal multisets add with the same sign.
Choose x attaining d.

When d=n use \(F(U)=U_x Q_x(U)\). Otherwise use
\(F(U)=U_x E[q_1\sum_i X_i\mid X_1=x,U]\).
In the latter case the degree-d terms have n−d slots outside their subset.
Only multiplication by the pilot in one of these slots can raise the degree.
The degree-(d+1) part before multiplying by \(U_x\) is
\((n-d)(m-a)Q_{x,d}\), where the final factor is the degree-d part of Q.
In both cases F has degree exactly t. Subtracting \(k\mu U_x Q_x\) in the
second case does not affect that degree.

Pick t+1 equally spaced full-support U vectors on a line where F has degree t.
The code searches directions from the uniform law towards a shrunken order-t
simplex grid. Such a grid determines polynomials of degree at most t:
on the original barycentric grid, products of falling factorials of the
scaled coordinates with total order t isolate individual grid points.
An invertible affine shrink preserves this property. Thus a direction
with nonzero leading coefficient exists.

Give point j probability \(\binom{t}{j}/2^t\) and sign \(B=(-1)^{t-j}\).
In each group generate the increment Z independently for each run, initially
uniform on (−1,0,1). Only when the pilot equals the chosen x, perturb these
probabilities by B/12 times (1,−2,1) if d=n, or (−1,0,1) otherwise.
Reverse the perturbation for the other population. Both keep all pilot laws.
The difference in probability of any tuple of r complete records is a
weighted sum of B times a polynomial of degree at most r in U, since all
odd powers of B equal B. The t-th finite difference kills it for r<t.
In particular the reference means agree. The unperturbed loss difference
vanishes because the increment has constant variance and zero mean.
The remaining differences are opposites and nonzero by the t-th difference
of F. This constructs the two populations returned by `witness`.

Each population is a sequence of (mixture weight, joint law) pairs. The
joint law maps (pilot, final) to probability. Each coordinate pair must be
unique after exact conversion. `verify` compares pilot mixtures,
checks the squared Euclidean distance between the two complete tuple laws
at width minus one by products of inner products, and computes both expected
losses directly. It verifies a lower-bound witness. The upper bound uses
the proof above.

## Related work and scope

[Grouped mixture identifiability](https://doi.org/10.1214/18-AOS1762)
studies recovery of entire mixtures with a component bound. Here the
number of latent types is unrestricted and only the decision is required.
[Polynomial estimation on discrete laws](https://proceedings.mlr.press/v202/kimpara23a.html)
motivates the degree argument. The linkage threshold concerns separate
observation laws, even with infinite data. It makes no claim about a
policy's usefulness in a particular scientific system.
