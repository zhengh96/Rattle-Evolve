# Which gaps in a record matter for this decision?

Two sensors each recorded at most one reading per scheduled slot. Values
are in order. Some readings and their timestamps are missing. Does a
diagnostic ever trigger when we discard successively longer prefixes
of the schedule? Sometimes one comparison against the event log settles
the entire question.

## Try it

There are four slots numbered 0 through 3. The two streams have 3 and 4
readings. Check cuts 0, 1 and 2. Only one state triggers the diagnostic.

```python
from rattle_evolve.cut_queries import plan

audit = plan(slots=4, counts=(3, 4), last=2, hits=[(2, 1, 2)])
print(audit.questions)     # ((2, 0, 2),)
print(audit.decide([True]))   # False
print(audit.decide([False]))  # True
```

A hit `(k, i, j)` means that after discarding the first k slots, i and j
readings remain and this state triggers the event. Supply the complete
list of hits. For example, evaluate a statistic on the corresponding
two suffixes at each possible cut, using a certified comparison if
roundoff could affect the answer. Omitting a state declares it safe.

A question `(k, stream, rank)` asks whether the indicated reading counted
**from the end** occupies slot k or later. Rank starts at one, stream at
zero. In the example, ask whether the penultimate reading of the first
sensor occurred in slot 2 or 3. A yes leaves two readings in that stream,
a no leaves just one. Supply booleans in the returned order. An empty
question list means `decide([])` already resolves the event. Replies that
cannot jointly occur raise an error.

## What the guarantee covers

Each stream can occupy any subset of the schedule with its recorded
size. All pairs of such subsets are allowed. A single pair must explain
every cut. If sensors share failures, timestamps can be reordered, or
a decision depends on more than the cut and remaining counts, revisit
the model. With correlated failures even the minimum can change.

The returned questions form the unique smallest **fixed** subset of
these rank comparisons sufficient for all schedules. A whole count
lookup at a given cut and stream can answer multiple comparisons at
once. Adaptive queries, richer questions and total storage costs are
different problems. This is a way to request missing information for
one specified decision. Keep the original log for future uses.

## Why the local test suffices

At cut zero a stream has m readings. After k slots its count lies between
max(0, m−k) and min(m, slots−k). Each transition decreases the count by
zero or one. Every such path extends to a schedule by placing the final
remaining readings in unused slots after the cut.

The usual test for an [essential variable](https://arxiv.org/pdf/math/0701332#page=2)
looks for a change of output when one input changes. Here the rank
answers constrain one another. First compute which states can be
reached by a safe prefix and which admit a safe continuation. At a safe
state, try moving one count by one into a hit. Both alternatives must
share a reachable safe predecessor and, except at the last cut, a common
safe continuation starting at the next cut. Such a pair of histories
differs in just one rank answer. Any sufficient list must include it.

For sufficiency, fix the replies to the retained questions. They impose
a lower and an upper count at each cut. All compatible paths are connected
by moves that change a single count by one while respecting those bounds.
To see this, the pointwise minimum of two paths is also legal. Lower
either path toward that minimum. At its first count strictly above the
minimum, the incoming step must be flat. Follow the flat stretch to its
last count. This count is still strictly above the minimum because the
minimum never increases. Lower it by one. The incoming step becomes a
descent. The outgoing step, if present, changes from a descent to a flat
step. The move stays above or on the minimum.
Iterating connects both paths. Apply the argument to each stream.
A change of decision along this chain would require a retained comparison
to flip, contradicting the fixed replies.

The implementation builds the smallest compatible path by propagating
lower bounds backward, then enforcing the unit descent limit forward.
It checks upper bounds before evaluating the event. Time and space are
linear in the total number of feasible count pairs across cuts plus
input size, apart from sorting the output, with expected constant-time
set operations. The number of
pairs itself can be large. Tests enumerate complete histories for small
schedules and compare all essential questions with the result.
