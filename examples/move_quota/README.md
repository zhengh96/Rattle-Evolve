# How often must a move leave its allowed neighborhood?

Suppose you can afford an unrestricted proposal only some of the time. Before
implementing it, identify a set of forward parents S whose **local** matches
must land in a set T. Keep the two probabilities p = P(S) and q = Q(T), the
event definitions and a justification for the restriction. A false restriction
can invalidate an exclusion. A superset of possible destinations is safe.

This example gives an optimistic ceiling using just those two probabilities.
It needs Python 3.12 and the standard library. From this directory run
`python test_quota.py` and try the following synthetic example.

~~~python
from fractions import Fraction as F
from quota import envelope

for a in (F(1, 4), F(1, 2), F(3, 4)):
    lo, hi = envelope(F(9, 10), F(1, 10), a, F(1, 8))
    print(a, round(float(hi), 6), hi < F(3, 5))
~~~

The three ceilings round to 0.569983, 0.479286 and 0.569983. Each rules out
0.60 at its **specified** forward fraction. Check every split of interest.
Use the fractions for decisions. If the threshold lies above the lower
endpoint but at or below the upper endpoint, the calculation is unresolved.
Even an attainable *relaxed* score need not correspond to a physical move.

## What is being bounded?

Let f and r be two probability laws on matched records. A record has a
forward parent class, a reverse parent class and a local or global mode.
Only the forward row sums and reverse column sums are fixed. A proposal
may fail on one side, with zero matching mass on the other. Its cost is
still charged. Local S to outside T is forbidden. All global pairs are
allowed. The quota c bounds the **expected** fraction of global trials,
weighted by the directional sampling shares a and b = 1 − a. It permits
state-dependent selection and unequal rates in the two directions.

The objective is U = Σ fr/(af + br), with zero for empty pairs. At equal
sampling it is the sum of harmonic means. For the connection to the large
sample variance of a two-sided free energy estimator, see
[Hahn and Then, equations 5 and 17](https://arxiv.org/pdf/0904.0625#page=3).
Using that formula additionally requires the appropriate sampling and
work identities. Replacing probabilities by histogram frequencies tests
the empirical laws only. The example does not establish equilibrium,
convergence, cost per move or finite-sample accuracy.

## Why the interval is certified

Write X = af and Y = br. Multiply U by ab. Every matched record then
contributes XY/(X+Y). Combining records cannot reduce this sum since

    XY/(X+Y) = min over 0 ≤ z ≤ 1 of X z² + Y (1−z)².

If p ≤ q a common local law exists. Otherwise the excess d = p − q
can be sent globally in both directions, reaching U = 1 when c ≥ d.
For 0 < c < d let u + v = c with 0 ≤ u ≤ ad and 0 ≤ v ≤ bd.
Write x = ap, y = bq, r₀ = a(1−p), s = b(1−q). Use these three
weighted mass pairs, in the order forward, reverse.

| Mode | Pair | Weighted masses |
|---|---|---|
| local | S to T | x−u, y |
| local | outside S to outside T | r₀, s−v |
| global | S to outside T | u, v |

This gives the lower bound. For the upper bound choose L = y/(x−u+y)
and R = r₀/(r₀+s−v), so L ≤ b and R ≤ a. If either denominator
vanishes use any value in [0,b] for L or [0,a] for R respectively.

Assign prices L² and (1−R)² to the two rows, and (1−L)² and R²
to the two columns. These prices cover every local pair by the minimum
identity above, since L+R ≤ 1. They are exact on the two displayed
local pairs. This also proves the zero-budget formula with u = v = 0.

For global pairs set w = (1+L²−R²)/2. Adding the same nonnegative
surcharge w²−L² = (1−w)²−R² to both sides covers every global pair.
Thus the upper price uses at most c times this surcharge even if a
different strategy spends less or puts more mass on one direction.
For the displayed global pair, using w instead of its minimizing v/c
costs precisely c(w−v/c)². Divide by ab to obtain the certified gap.

As u increases, w increases weakly and v/c decreases. At the left
endpoint w can be chosen at most v/c, at the right at least v/c.
Empty-pair price intervals fill endpoint jumps. The code checks both
ends and bisects until the gap is at most 10⁻¹⁰. Inputs must be exact
integers or fractions. Large denominators can be expensive.

This is a two-event specialization. For related work on optimizing
refinements on general graphs without the extra budget see
[Chan and Xue, ITCS 2025](https://doi.org/10.4230/LIPIcs.ITCS.2025.35).
Changing the measurement law, allowed pairs or charging rules requires
a new argument.
