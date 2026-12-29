# Can one scale explain only the differences you requested?

Two instruments measure four items. Instrument 1 reads 12, 10, 5, 4 for A, B, C, D. Instrument 2 reads 12, 10, 9, 8. Both agree that A exceeds B by 2 and C exceeds D by 1. They disagree on A minus C. Requiring agreement on that extra pair would reject a perfectly feasible request.

~~~python
from rattle_evolve.reported import Assignment, Conflict, solve, verify

rows = [("i1", "A", "B", 2, 2), ("i2", "A", "B", 2, 2),
        ("j1", "C", "D", 1, 1), ("j2", "C", "D", 1, 1)]
fit = solve(rows)
assert isinstance(fit, Assignment)
verify(rows, fit)

extended = rows + [("k1", "A", "C", 7, 7), ("k2", "A", "C", 3, 3)]
conflict = solve(extended)
assert isinstance(conflict, Conflict)
verify(extended, conflict)
~~~

## How many targets can be met together?

Consider three sensor offsets. Each of three proposed calibrations works on its own.
Any two work together. All three would sum to a nonzero difference around a closed loop.

~~~python
from rattle_evolve.reported import Assignment, Packing, pack_conflicts, verify_packing

goals = [("x", "a", "b", 1, 1), ("y", "b", "c", 1, 1), ("z", "c", "a", 1, 1)]
proof = pack_conflicts([], goals)
assert verify_packing([], goals, proof).upper == 2
table = Assignment({"a": 2, "b": 1, "c": 0})
assert verify_packing([], goals, Packing(table, proof.conflicts)) == (2, 2)
~~~

Place physical restrictions in the first argument and equally valuable target intervals
in the second. Every row needs a unique ID across both inputs. For a fixed table with
a tolerance per comparison, each comparison counts as one target. Use one common integer
unit for all rows, including the witness. A witness must assign every named item.

Each signed contradiction returned by `solve` proves that some row on its walk must
fail. Required rows hold on every acceptable table. If no two walks share a target ID,
each forces a different missed target. Required rows may appear in many walks. Subtract
the number of walks from the total target count to get an upper bound. A table satisfying
all required rows gives the lower bound by direct counting.

`pack_conflicts` removes every target in a discovered conflict from further search.
The final assignment can still meet some removed targets. Its quality and the number
of disjoint walks depend on search order. Supply verified short conflicts from a separate
search as `initial` to try a different packing. Preserve the best valid witness and
the best complete set of walks, even if found in separate runs. `verify_packing`
checks both against the source rows without running the solver. It rejects overlapping
target sets. Inconsistent required rows preclude a feasible table.

An open gap gives no exact optimum. A union of intervals with a gap needs separate
branches. Filling the gap enlarges the feasible set. Likewise, breaking one scored
request into several rows changes its value. Scores obtained with access to the
answers cannot establish predictive accuracy.

Each unique report ID identifies one closed interval on the difference between the left and right item. Use signed integers in a common unit, for example hundredths of a log unit. Preserve repeated comparisons with distinct IDs. To reverse a comparison, swap the items and replace [lo, hi] with [−hi, −lo]. Missing pairs add no constraints. A disconnected set of measurements cannot determine relative offsets across components.

The solver uses the Bellman–Ford relaxation for difference constraints. Each row supplies two directed lower bounds. A step with sign +1 goes from right to left and adds lo. A step with sign −1 goes from left to right and adds −hi. Every closed walk must sum to at most zero. A conflict lists signed report IDs whose walk returns to the starting point with a strictly positive sum. Otherwise, longest path weights from a zero source provide an assignment. Without a positive circuit, removing loops cannot reduce a path's weight. With n items and m reports at most n relaxation passes suffice, using O(nm) arithmetic operations and O(n+m) memory.

The verifier tests the returned assignment against **every** original interval or adds up the indicated walk. It does not optimize or inspect the source of the rows. A conflict proves that the stated intervals cannot hold together. A fit leaves the choice of intervals, experimental provenance and scientific validity open. For transfer between experiments, review the [selection guide](../skills/check-reported-pairs/SKILL.md) before changing the comparison set.
