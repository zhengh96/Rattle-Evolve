# Can selecting from a pool dilute dependence on earlier draws?

A simulator can start two components at the beginning of the same random stream. One builds a context, such as an initial condition. The other ranks candidates. Both can pass marginal tests while producing the wrong joint law. Use separate streams in a new design. This calculation is for deciding whether a particular bounded reading from an old design could be sensitive to the reuse.

## Example

Suppose the context reads one candidate, then reads a second if the first candidate's fair bit is zero. Rank ten candidates using a fixed score of each record alone and keep one. Break ties with fresh independent continuous marks.

```python
from fractions import Fraction as F
from rattle_evolve.prefix import bound

out = bound(10, 1, [1, F(1, 2), 0])
assert out.upper == F(11, 36)
assert out.cutoff == 2
```

The total variation distance between the joint law of context and winner and the product of their marginal laws is at most 11/36. This loose bound does not show an error occurred. If the context instead always reads one record among 1,000 candidates, `bound(1000, 1, [1, 0]).upper` is 1/500. For a fixed event this limits the change in probability to 0.002. For a reading in [a,b] multiply by b−a. There is no such direct guarantee for an unbounded exponential average or its logarithm.

## What must be true

- Start with N independent, identically distributed records. Fix any shared environment before making the comparison. Both marginal laws must use that same environment.
- K is a stopping time in whole records. Whether record i is needed must be decided **before** reading it. Count partial reads as a whole record. The context may use the stopped prefix and its own independent randomness. It must not access later records or random marks used for selection. If it can read beyond the pool, supply a valid bound for that possibility.
- Each candidate receives a key from its own record and optional fresh independent marks using the same rule. No dependence on the context, other candidates or index. Use independent continuous tie breakers, not slot order. Select the first k in ranked order, with k fixed before sampling. For positive item weights, independent exponential clocks divided by weight implement sequential weighted sampling without replacement. This ranking has the same law as adding independent Gumbel noise to log weights and taking the largest k. See [Kool, van Hoof and Welling (2019)](https://proceedings.mlr.press/v97/kool19a.html). The coupling below is a separate argument.
- Retain only winners, their indices and relative order, or a fixed function of them. Returning the pool mean, the normalization sum or scores computed against all candidates changes the question. Fresh random processing of the two outputs is allowed if the same conditional rule is used in both worlds.
- Supply a nonincreasing sequence of exact upper bounds on P(K≥1), P(K≥2), …, P(K≥m+1), with 0≤m≤N. The last entry pays for stopping later than m. Use zero only for a justified hard cap. Observed frequencies are not certified bounds. Unmodelled software dependence or numerical artifacts need a separate check.

## Coupling proof

For any cutoff c from 0 through m, preserve the context and replace the first K candidates by fresh independent ones when K≤c. Otherwise replace the whole pool. Given the stopped history, the unused suffix is still iid, so the modified pool has its original law and is independent of the context. Give corresponding records the same independent ranking marks in both pools.

Pay P(K>c) for the full replacement branch. On the remaining branch, the ordered winners agree if neither list includes a replaced slot. For i≤c, the chance that K≥i and slot i wins in the replacement pool is P(K≥i) k/N. For the original pool the event K≥i sees none of slots i through N. Slot i must rank in the top k of that suffix to win globally. By symmetry the joint probability is at most P(K≥i) min(1,k/(N−i+1)). Add these bounds. A coupling's mismatch probability bounds total variation, since any event's indicators can differ only on a mismatch. Minimize over c, using the earliest cutoff on ties. The returned cutoff is a proof choice, not a change to the historical sampler.

**Counterexample to reuse on whole pools.** Let the context be the first iid continuous value and retain the full list. The context equals an entry with probability one. With independent streams the probability is zero. The small single-winner bound gives no protection here. Even for one winner, scoring by proximity to the context makes the first record win almost surely, violating the fixed-key condition.

## Recheck or replace

Run `python -m rattle_evolve --check prefix` to check the 11/36 example. From the source root, run `python -m unittest discover -s tests -p test_prefix.py` for an independent check. It enumerates fair-bit records and tie permutations for a data-dependent stopping time, then computes total variation directly from counts.

The bound uses exact fractions, with one pass over the supplied bounds and potentially growing denominators. The script cannot verify the sampling assumptions. When they fail, reconstruct the actual joint law or replay with separate streams. A useful improvement includes a reproducible example, its sampling law and an independent joint calculation. Removing the call restores the original workflow.
