# Which simultaneous visits can a table still identify?

Suppose a simulation saves each replica's visit totals by window. A later researcher asks how often two windows held replicas from different starting groups at the same instant. The full table can be more informative than the two marginal totals. It can also leave the answer completely open.

Use Python 3.12 with the installed package. Run `python -I -m rattle_evolve --check visits` for a small synthetic check. Here each row follows a persistent carrier over two ticks. Each column represents a window.

```python
from rattle_evolve.visits import bounds, verify

table = ((1, 0, 0, 1), (0, 1, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1))
group = {0, 2}
low, high = bounds(table, group, 0, 1)
assert verify(table, group, 0, 1, (low, high))
assert (low.joint, high.joint) == (0, 1)
assert (high.opposite, low.opposite) == (0, 2)
```

On one history, assignments by carrier are (0,1,2,3) followed by (3,2,1,0). On another they are (0,2,1,3) followed by (3,1,2,0). Both give this table. In the first, the two windows always hold different groups. In the second they never do. For contrast, replace the second tick of the first history by (1,2,3,0). All four group totals by window stay the same. Now the full table forces different groups in both ticks.

## Contract

Use a square list or tuple of rows of nonnegative Python integers. All row and column sums must equal the same number of ticks. The indices start at zero. Pass a reusable sequence or set of distinct carriers as the group. Keep it unchanged between solving and checking. Each tick assigns exactly one carrier to each window. Adjacent ticks may use any two permutations. Initial state, allowed swaps, timestamps and continuity constraints can narrow the feasible set. Each pair is considered separately.

Let x and y be the group's counts at windows i and j. Each integer z from `low.joint` through `high.joint` is attainable. Counts for the two ordered disagreements are x−z and y−z. Their sum is x+y−2z, so opposite counts decrease by **two**. A bound on possible histories has no sampling confidence level. An origin label need not agree with a physical conformation.

## Checking a result without a flow solver

Select the x ticks on which a group member holds i. Their visit table A must satisfy 0 ≤ A ≤ M entry by entry, row and column sums x, and only group members can reach i. Every such A works. A regular integer table of degree d > 0 admits a perfect matching on its positive entries since any k rows carry kd units to columns of capacity d each. Subtract a matching and repeat. Apply this argument both to A and to M−A. Each endpoint's `part` is such an A.

To bound z below, remove the arcs from the group to j. For the upper endpoint remove the complement's arcs to j instead. With n rows, let D be nx minus the maximum flow in the reduced network. Source-to-row and column-to-sink capacities are x, and row-to-column capacities are the allowed counts. Any full flow loses at least D units on the removed arcs. Conversely restore those arcs and augment a maximum reduced flow to full value. Each simple augmenting path uses at most one restored forward arc because all end at j. Hence the missing D units suffice. The endpoints are D for the first deletion and x−D for the second, using their respective deficits.

The source-side rows R and columns C certify a cut of capacity x(n−|R|+|C|) plus the allowed counts from R to columns outside C. Check the deficit against the exhibited missing count. `verify` performs these sums and checks both subtables. For intermediate z, interpolate the two tables and split j into group and complement columns with demands z and x−z. This feasible fractional flow has an integral counterpart by integrality of network flow. No enumeration of ticks is needed.

## What to retain

A path alternating an identity assignment and its reversal three times and the same six ticks sorted by assignment agree on every simultaneous count. A carrier starting at an end returns twice in the first path and never in the second. Preserve the state sequence with its clock and carrier identities if a later question might concern persistence, round trips or alignment with energies. For only the endpoint path, record the two endpoint carriers at each tick. Two four-bit indices fit in one byte for up to 16 carriers.

The [OpenFE simulation health guide](https://docs.openfe.org/en/stable/guide/results/simulation_health.html#replica-exchange-and-mixing) uses state histories to inspect mixing. Repeated visits alone do not certify equilibration. Keep structural labels separately when they can change during the run. For a previous installation, restore its pinned commit in a clean environment. This module does not rewrite any data.
