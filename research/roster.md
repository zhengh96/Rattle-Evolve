# First windows with incomplete follow-up

Each record contains the original start ID, number of observations checked, and one-based first hit or `None`. In this synthetic example the first record includes a continuation. It counts once.

```python
from fractions import Fraction
from rattle_evolve.roster import first_window

counts = first_window(3, [("A", 4, 4), ("B", 2, None), ("C", 2, 2), ("D", 3, None)])
assert (counts.missed, counts.hit, counts.unresolved) == (2, 1, 1)
assert counts.fractions == (Fraction(1, 2), Fraction(3, 4))
```

The two endpoints of `counts.fractions` are the smallest and largest possible fractions on this roster. They are not a confidence interval. No extrapolation to future observations follows from these four records.

A fixed experiment has a roster of starts and a fixed signal. For each start check a consecutive prefix. At a chosen duration count how many starts could have missed the signal at every observation from the beginning. Count time in observations with the initial observation numbered one.

First join continuations to their original starts. Verify the same origin, clock, event and unchanged prefix before replacing a shorter record. Keep starts with no observations. Resolve any forks explicitly using the design fixed before seeing outcomes. A string ID can detect a repeated label but cannot prove that two labels have different origins. A signal in the last frame alone cannot describe the entire prefix.

Let M count inspected windows without a hit, H count starts known to hit by the requested duration and N count all starts. A truncated record containing a hit already contributes to H. A first hit after the requested duration contributes to M. The other N−H−M records have no known hit and end too early.

The fraction of complete misses lies between M/N and (N−H)/N. To attain the lower endpoint, append a hit immediately after each unfinished no-hit prefix. To attain the upper endpoint, append no hits. These two assignments also attain the whole respective curves across durations. Every intervening integer count is attainable at a fixed duration if missing tails are unrestricted.

These bounds describe this list only. There is no sampling model, confidence level or claim about a new run. The list may contain dependent starts. A selection-biased list can describe only its members. Do not pass these fractions as population probabilities to the trajectory routines.

## Synthetic check

At duration two, two complete records both read miss, miss, hit, hit. A third stops after its first miss. The original fraction of complete misses lies in [2/3, 1]. Counting all six sliding windows of length two instead gives 2/6. Those windows have different starting times. Dropping the short record also changes the roster.

Run the installed tests in tests/test_roster.py. They enumerate every binary completion for pairs of prefixes of lengths zero through three and durations one through three.
