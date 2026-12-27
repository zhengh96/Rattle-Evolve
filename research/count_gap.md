# Can later running means identify a missing count?

A sensor counts events once a minute. Its archive has a gap in minute
three. Each surviving row gives the count for that minute and displays
the mean since the start of the experiment. The counts on either side of
the gap are 1 and 0. Could the missing count be larger than both?

```python
from rattle_evolve.count_gap import bounds

counts = [1, 1, None, 0, 0]
ticks  = [1, 1, None, 1, 0]
assert bounds(counts, ticks, scale=1, rule="floor") == (2, 2)
assert bounds(counts, ticks, scale=1, rule="one_tick") == (0, 3)
```

**If the instrument rounds down, the missing contribution is 2.**
The fourth display requires the sum 2 + x to reach at least 4. The fifth
requires the same sum to stay below 5. If all we know is that every
display is within one tick of the mean, all integers from 0 to 3 work.

**Even a unique answer can be wrong.** Suppose instead the instrument
rounds to the nearest integer with ties up. A missing count of 0 then
produces the same visible rows. The last two means are 0.5 and 0.4.
Both intact early displays pass all three conventions. Check the
instrument or a separate calibration record before choosing a rule.

## Inputs and guarantees

* Keep the index of every observation since accumulation began. Mark one
  interior gap with `None` in both sequences. There must be a known display
  on each side. Every step adds one equally weighted, nonnegative integer.
* Encode the display in integer ticks. For hundredths, use `scale=100`
  and pass 123 for 1.23. Avoid converting through binary floating point.
  The scale is fixed throughout the display window.
* An initial interval may have counts but no comparable displays. Supply
  leading `None` entries only in the tick sequence. Those counts still
  enter the sum. Do not discard conflicting displays to get a fit.
* `floor` means exact downward rounding. `one_tick` allows absolute error
  of at most one tick, inclusive, independently at each step. Both
  return the smallest and largest possible contribution as Python integers.
  Every integer between them works under the specified model.
* A `Conflict` exception identifies the first impossible prefix encountered.
  Other malformed inputs can raise `ValueError`. A prefix check can reject
  an inconsistent model. Agreement cannot establish the rule, the clock,
  or whether the recorder copied an earlier value.

## Why the interval is sharp

Let t be the one-based step, m the displayed tick count, q the scale and
S the sum of all known counts through t. After the gap the scaled total
is q(S + x). Under downward rounding it must lie in the integer interval
[tm, t(m + 1) − 1]. Under the symmetric error model it must lie in
[t(m − 1), t(m + 1)]. Before the gap use x = 0.

Divide each bound by q, round the lower bound up and the upper bound
down, then subtract S. Intersect those intervals with the nonnegative
integers. Every remaining x reproduces all constraints, since the same
unknown enters each later sum once. One pass suffices with a constant
number of integer accumulators. A general weighted mean, moving window,
hidden reset or unknown denominator needs a different model.

## Verify or return a correction

Run `python -m rattle_evolve --check count_gap`. The additional test
`tests/test_count_gap.py` enumerates small forward examples and checks
malformed inputs, boundary values and large integers. For a new archive,
mask both fields of known rows and check the entire returned interval
against the hidden contribution. Count ambiguous and inconsistent
answers separately. Include cases where both neighboring counts agree
but the missing value differs. Compare with copying a neighbor on the
same rows. Retain the raw observations unchanged.

The example is synthetic. No experimental accuracy or transfer benefit
is claimed. To return an improvement, include a redistributable
counterexample, the recording convention, and the cost of verifying it.
See [the transfer guide](transfer.md). To remove this capability, return
to the preceding preview, 0.3.0rc17.
