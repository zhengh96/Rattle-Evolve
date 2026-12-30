# Which measurement panel should I buy first?

Several sensors report intervals for differences between readings. You can
pay to inspect individual sensors or buy a panel that reads several at once.
You want to name **one specific violated report** even if the readings are
as unhelpful as possible. A cycle can prove an inconsistency without telling
you which report failed.

## Five sensors

Each directed edge below predicts a rise between 1 and 2. Single sensors
cost two units each. The lab also sells the pair (0, 2) for three.

```python
from rattle_evolve.panels import options, reply

edges = [(i, (i + 1) % 4, 1, 2) for i in range(4)] + [(1, 4, 1, 2), (4, 0, 1, 2)]
offers = [(2, (i,)) for i in range(5)] + [(3, (0, 2))]
assert options(5, edges, offers, {}, 5) == (5, "buy", (5,))
assert options(5, edges, offers, {0: 0, 2: 2}, 2) == (2, "buy", (3,))
assert options(5, edges, offers, {0: 0, 2: 2, 3: 4}, 0) == (0, "edge", (3,))
```

The pair splits the four-edge cycle. If reading 2 minus reading 0 is below
2, buy sensor 1. Otherwise buy sensor 3. In either case the two reports
on that side cannot both hold. Inspect the readings to name the failed one.
A fixed list would cost at least six. At price five the pair and one more
sensor never contain a full cycle, and two individual sensors are insufficient.
Buying the three individual sensors on the triangle costs six and works.

To see why starting with sensor 0 alone is risky, request a possible reply
that defeats the proposed order at this budget.

```python
bad = reply(5, edges, offers, {}, 5, 0)
assert options(5, edges, offers, bad, 3) is None
```

## Contract

* Vertices use zero-based indices. An edge (u, v, low, high) accepts
  low ≤ reading[v] − reading[u] ≤ high. Include all tolerances in advance.
  Give bounds and readings as Python integers or exact fractions.Fraction
  values. For example use Fraction("0.1") for a decimal specification.
* An offer (price, vertices) has a positive integer price. Every member is
  read at once. Existing readings persist across orders. A repeat costs the
  full listed price and cannot change a value. The cap is a nonnegative
  integer. Readings can otherwise take arbitrary real values.
* options returns the minimum worst-case cost, a kind and a tuple of
  **all tied input indices**. For buy, choose one offer and pay its price.
  Add the returned readings to known, deduct the payment from the available
  cap and call again. For edge, every listed report is already violated.
  None means the budget cannot guarantee success. It does not validate any
  report.
* reply accepts an extra argument, the proposed first offer index. It
  returns an extension of known that defeats this purchase even with optimal
  continuation. It raises Guaranteed (a subclass of ValueError) when that
  purchase forces success. Handle Guaranteed separately from input errors.
* Do not use this model for uncertain panel availability, batch offsets,
  partial results, prior restrictions linking unread values or a requirement
  to locate one error **per** model. If readings have hard errors, widening
  the intervals can protect a single accusation. It need not describe joint
  consistency across reports.

## Check the guarantee

At zero budget, the histories avoiding a certificate satisfy every difference
constraint between observed vertices. Write each as a lower bound in one
direction and store the maximum lower bound per ordered pair.

For each affordable first offer, start with the table for the remaining
budget. Eliminate only the vertices in this offer. At a pivot, every incoming
lower bound must fit under every outgoing upper bound. Adding the two arc
weights gives exactly these conditions. A strictly positive cycle entirely
inside the panel leaves no possible response. Otherwise the projected
bounds between known vertices suffice. One can reinsert the eliminated
values from their nonempty intervals. Overlap with known readings adds only
constraints already implied on the observed set.

To defeat the laboratory, every affordable first offer must admit such a
response. Responses can differ between offers. Intersect the projections
by taking entrywise maxima. Closing through the union of all offers at this
step would give away unpaid readings. Induction on the budget establishes
the result for arbitrary adaptive choices. A defeating transcript is
consistent with a single full assignment because the strategy sees only one
branch and readings persist.

The implementation skips a price event when its child table has not changed.
With n sensors, m offers of at most k sensors, and cap B, the main loop
uses at most O(B m k n²) arithmetic operations, plus queue overhead and an
initial feasibility check costing up to O(n³). It can retain O(B n²) table
entries. Large denominators and many distinct price sums can be expensive.
These are planning costs in addition to the price of measurements.

Background on projection and consistent partial assignments is in
[Dechter, Meiri and Pearl, Theorems 3.1 and 3.3](https://doi.org/10.1016/0004-3702(91)90006-6).

Run `python -m rattle_evolve --check panels` to check the installed example.
