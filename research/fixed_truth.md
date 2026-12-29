# Can repeated estimates rule out a 95% accuracy claim before a reference arrives?

A solver claims that each complete run lands within a stated distance of the same unknown value with probability at least 95%, even given the earlier results. You can sometimes challenge that claim without knowing the value. Three estimates at 0, 3 and 6 with tolerance 1 cannot all be close to any common answer. Every possible answer misses at least twice.

## Use one ordered stream

Choose the method, scalar target, units, budget per attempt, absolute tolerance and stream before looking. Independent repeats of a fixed procedure are one possible design. Keep all complete attempts in their original order. An invalid attempt counts as a miss for every possible truth. Call the function again with the **full prefix** as new results arrive, up to 32 attempts. Stop on the first rejection. Do not split a long record after inspection or restart the test when the result is inconvenient.

```python
from fractions import Fraction
from rattle_evolve.fixed_truth import first_rejection

assert first_rejection([0, 3, 6], 1) == 3
assert first_rejection([2, None, None], Fraction("0.1")) == 3
assert first_rejection([0, 2] * 16, 1) is None
```

The return value is the number of attempts at the first rejection. A returned `None` means unresolved. All 32 values could agree on a wrong answer. An input `None` means an unsuccessful attempt. Use Python integers, finite floats or fractions and a nonnegative tolerance in the same units. Floats are interpreted as stored. If measurement or reporting error is material, account for it when specifying the claim. The comparison is inclusive at both endpoints.

Run `python -I -m rattle_evolve --check fixed_truth` after installation. For the numerical and statistical controls see `tests/test_fixed_truth.py`.

## Which answers survive?

Keep any real value whose cumulative misses have remained below the following limits at **every** look.

| Attempts so far | Remove an answer at this many misses |
|---|---|
| 1–2 | No removal |
| 3–6 | 2 |
| 7–9 | 3 |
| 10–15 | 4 |
| 16–32 | 5 |

Reject the reliability claim when no answer survives. For example, at tolerance 1 consider the estimates 0, 0, 1.5, 1.5, 1.5, 3, 3, 3. After six attempts, 1 survives and 2 has been removed. After eight, 2 fits the current count and 1 fails. No answer fits both histories. Checking only the latest count would miss this contradiction.

For scalar observations, each hit constrains the truth to a closed interval. If a candidate hits anything, the largest left endpoint among those hits keeps all of them. Checking the finite set of left endpoints is therefore sufficient. Checking a whole supplied prefix at once gives the same first rejection as calling after each observation. If there are no hits, all candidates miss equally.

## Error control

Fix any one true value satisfying the claim. Removing every candidate requires removing this particular value. Its conditional failure chance is at most 1/20 at each step. The cumulative failures are dominated by independent Bernoulli trials of probability 1/20. One coupling uses a fresh uniform variable per step, counting an actual miss below its conditional probability and a comparison miss below 1/20. Crossing the boundary is increasing in those indicators. No search penalty for the center is needed.

For the comparison process, survival to 32 requires at most 1, 2, 3 and 4 cumulative misses at times 6, 9, 15 and 32. Counting paths within these four blocks yields 1, 32, 481, 4,531 and 29,597 surviving paths with 0 through 4 misses respectively. With these counts cₖ the probability of any false rejection is bounded by

    1 − Σₖ cₖ 19^(32−k) / 20^32 = 0.049976724159… .

Independent trials giving the truth on success and an invalid answer on failure attain the bound. A single final look at five misses has risk about 0.02035. The earlier looks spend some of the remaining error allowance. The displayed schedule minimizes expected attempts in a restricted design calculation with a **known** center and independent 50% miss chance. Enumerate nondecreasing last looks for the 2, 3 and 4 miss stages in 0..32. At each time t use the smallest such threshold k with k < t and last look ≥ t, else use 5. Keep schedules with crossing probability ≤ 0.05 under the null and take the lexicographically first minimizer. Other costs, miss rates and unknown-center distributions may favor other designs.

## Limits and alternatives

This is a one-stream test. It does not protect a search over methods, thresholds or targets. A guarantee averaged across a shared random start can fail the conditional assumption. For example, with probability 5% a bad start may cause every attempt to fail. Treating its descendants as fresh starts can make repeated failures look much more surprising than they are. For a finite list of predictions inspected without replacement against trusted values, see [inspection](inspection.md).

The method combines [exact binomial sequential designs](https://keaven.github.io/gsd-tech-manual/binomial-exact.html) with the [running intersection of confidence sets for a stationary parameter](https://arxiv.org/abs/1810.08240). The calculation here is finite and one-sided. It supplies no confidence guarantee for a changing target.
