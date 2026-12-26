# Can we stop verifying predictions early?

Suppose a previous researcher supplied predictions that you can replace with expensive measurements. A project allows at most two errors in the delivered table. What is the chance of exceeding that limit if you check the table in batches?

## A synthetic decision

```python
from fractions import Fraction as Q
from rattle_evolve.inspection import assess, severe_floor

first, second, final = (36, 0), (44, 2), (53, 53)
limit = Q(1, 20)
for early in (first, second):
    assert assess(55, 2, [early, final]).worst_risk <= limit

unsafe = assess(55, 2, [first, second, final])
assert unsafe.risk[5] == Q(19442, 386529) > limit
report = assess(55, 2)
if report.worst_risk > limit:
    raise ValueError("use a full census")
print(report.stops, report.checks[5])
```

Each early rule passes on its own. Using both can exceed the limit when exactly five predictions are wrong. Supplying a schedule scores it even if unsafe. Compare `worst_risk` to the limit **before sampling**. Without a schedule the function builds a feasible example for a 5% limit. It tries thresholds in order at twentieths of the batch rounded up, ending at n−k. It does not minimize cost.

## Executing a frozen plan

1. Freeze the batch, predictions and binary error criterion. If some positions are mandatory, check and correct those first. Budget for them separately. Use the remaining population size n and the remaining allowed count k, with 0 ≤ k ≤ n ≤ 512.
2. Commit to the entire schedule before a fresh, independent uniform shuffle of these n positions. Inspect in that order without replacement. Obtain an exact trusted value, record whether the original answer failed and replace it, even if it passed.
3. A pair (t, j) means stop after t cumulative inspections if at most j errors were seen. A threshold of −1 continues. Checkpoints strictly increase and end at (n−k, n−k). Return the original prediction for each unchecked position. Missing evaluations, refitting or reordering break the contract. Fall back to complete verification.
4. `checks[f]` is the exact expected number inspected and `risk[f]` is the probability of more than k remaining errors given f initial errors. The count f is unknown during use. These arrays support planning scenarios. Only the worst risk across f protects an arbitrary fixed table. Add any mandatory inspections to the cost.

For each possible total f, the error locations are uniform over all subsets of size f. Count continuing binary prefixes with j errors at time t. Each has C(n−t, f−j) completions. Assign them to the first stop only and count a violation if f−j exceeds k. Summing over disjoint first stops accounts for repeated looks without assuming independent prediction errors. The implementation uses integer counts and exact fractions. The size limit keeps the finite calculation small.

The probability is over the single random permutation. It does not describe risk conditional on stopping early, the largest possible error, performance on new chemistry or joint risk across repeated uses. Complete-plan accounting follows [Hu et al., Theorem 1](https://doi.org/10.3390/math14183427). Here the criterion is an absolute remaining count. The paper considers a proportion of all defects. For a related full-inspection fallback see [NIST on rectifying inspection](https://www.itl.nist.gov/div898/handbook/pmc/section2/pmc243.htm).

## What if one severe error matters?

Suppose **every** admissible table must have probability at most α of leaving any severe error. A check reveals one value. Unchecked predictions stay fixed and the whole table must be delivered. Count positions that are already severe or could become severe with every other value and all side information unchanged. Exclude mandatory positions from this count.

```python
assert severe_floor(required=7, mutable=51, alpha=Q(1, 20)) == Q(1109, 20)
```

Even an adaptive policy needs at least 55.45 expected checks in this example. For each such position, run the policy with the same randomness on the original table and its severe alternative. Until the first query there, the observations coincide. Skipping that position has identical probability on both and guarantees a miss on the severe alternative. The probability is therefore at most α. Sum the query probabilities and add compulsory checks.

This is a necessary budget bound. It does not certify a plan or infer which alternatives are physically possible. A group measurement, a justified physical constraint or a different statistical target can change the result. A good historical ranking alone cannot eliminate a possible isolated error.

For an independent check, enumerate binary orders on a small lot and compare the first stopping time and remaining count against the returned arrays. When returning a discrepancy include the installed version, n, k, complete schedule, hypothesized total and exact counts. Use synthetic examples in public reports.
