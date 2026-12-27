# Can the audit detect a rare failure?

A proposed replacement should agree with a trusted reference. A disagreement is conclusive. A run of agreements is harder to interpret. If the only possible failure produces a discrepancy independently once per hundred checks on average, even 100 checks miss it with probability `(99/100)**100`, about 37%. To pass a correct method with certainty and pass that defective method at most 5% of the time requires **299 checks**.

Use this calculation before spending the verification budget. The probabilities describe possible flaws specified independently of the outcomes. They cannot be learned from silence alone.

## Inputs and decision

There are finitely many sites, such as classes of inputs to a numerical routine. Each check at a chosen site costs one unit and returns one bit. Under the good law all bits are zero. Under alternative i, checks at site i independently return one with probability qᵢ > 0, all other sites always return zero. No other information distinguishes the laws. The probability of passing a good method must be at least `power`. Under **each** alternative the probability of passing must be at most `alpha`.

```python
from fractions import Fraction as F
from rattle_evolve.rare import audit_budget

assert audit_budget([F(1, 100)], F(1, 20), 1).cap == 299
plan = audit_budget([F(1, 2), F(1, 2)], alpha=F(3, 10), power=F(4, 5))
assert plan.means == (F(3, 2), F(3, 2))
assert plan.fixed == 4
assert plan.cap == 3
assert plan.expected == F(12, 5)
```

In this synthetic two-site example, abstain without checking with probability 1/5. Otherwise toss an independent fair coin to assign either one check to the first site and two to the second, or the reverse. Pass only after the chosen checks all return zero. Under either alternative the probability of a false pass is exactly (4/5) × (1/2 + 1/4)/2 = 3/10. With one fixed count per site, two checks each are needed. If abstaining on a good method is unacceptable, use power 1.

In general, independently start with probability `plan.power`. Otherwise abstain. When starting, draw **one** independent uniform offset in [0,1) and call `plan.counts(offset)` once. Use that joint allocation. A deterministic example offset or independently rounded counts lose the joint guarantee. Exact rational simulation can draw a uniform integer in `range(D)` and divide by D using `Fraction`, where D is the least common multiple of the denominators of the means. All interval boundaries are multiples of 1/D. A detection permits early rejection. The expected cost is evaluated under the good law, counting abstentions.

## Why even adaptive checking needs this much

On good-law paths that pass, let Nᵢ count the visits to site i. Couple the internal random choices to those under alternative i. Observing zero on each of the same visits preserves that decision. Thus the false-pass probability is at least the good-law pass probability times the conditional mean of (1−qᵢ)^Nᵢ on passing paths. This mean must be at most alpha/power. The formula includes zero visits, with miss probability one.

Interpolate the miss probabilities linearly between successive integer counts. The resulting function is decreasing and convex up to the first zero. Its inverse at alpha/power lower-bounds the conditional mean count by Jensen's inequality. The sum of these bounds, rounded up, gives the hard cap. Rounding each up separately gives the fixed budget. Multiplication of the unrounded sum by power bounds expected good-law cost from below.

Shared rounding attains the bounds. Add the same uniform offset to each cumulative sum of the means, take floors, then take successive differences starting from zero. Each count mixes the two adjacent integers with the desired mean. The total never exceeds the cap. This proves the randomized cap is sharp for these alternatives, even allowing adaptive competitors. For fixed counts, use the componentwise ceilings and the same start probability.

This is closely related to the finite search problem in [Subelman, A hide–search game](https://doi.org/10.1017/S0021900200098429). For the single-site zero-event calculation, see [Hanley and Lippman-Hand](https://doi.org/10.1001/jama.1983.03330370053031).

## Where to stop

- Independent positive lower bounds on detection probabilities suffice for the stated false-pass protection if the independence model holds. The minimum is for the family containing the boundary rates. Without a positive lower bound a fixed number of silent trials cannot rule out arbitrarily rare alternatives at the requested power.
- A noisy reference, correlated starts, unequal costs or additional informative measurements change the question. This calculation does not establish that the chosen alternatives describe a real system.
- Use Python integers and fractions. Large exact inputs or lists can be costly. The solver raises `OverflowError` if the search for a rate would need an exponent beyond its per-power limit of one million divided by the bit length of the reduced miss denominator, rounded down. This limits individual powers only. Treat refusal as unresolved.
- Run `python -m rattle_evolve --check rare` and see `tests/test_rare.py` for exact integration over all rounding intervals in a heterogeneous example. For a new setting, record how its rates were established and what would invalidate them. If the setting changes, discard the old allocation and reassess the assumptions.
