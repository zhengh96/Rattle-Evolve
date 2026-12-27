# Can a different score extract more from the same binary records?

A machine alternates between idle (0) and busy (1). After seeing an idle
instant, record the next three readings. Two records survive, `001` and
`011`. You need a total of at least three points to change a decision.
Is it worth tuning another rule on this archive?

**Stop at two.** The repeating sequence `00011`, observed at a uniformly
random phase, gives both records after zeros. It has just two busy instants
per cycle. A rule that promises never to count more busy time than exists
on average cannot award three points to the two records together.

## Which rules qualify?

Choose one nonnegative function f on all binary words of the same positive
length m. For **every stationary binary process** with p = P(1) < 1 require

    E[f(next m readings) | current reading = 0] ≤ p / (1 − p).

The count of initial consecutive ones qualifies. It scores zero on the
two records above. Other rules can credit later observations. For example,
award two points to `011` alone. Every occurrence of `0011` consumes two
distinct ones.

The tool computes the maximum **total** over this class, weighted by the
given counts. The archive may be arbitrary. No claim that its source is
stationary is needed to calculate that total.

```python
from rattle_evolve.return_bound import solve, verify

counts = {"001": 1, "011": 1}
answer = solve(counts)
verify(counts, answer)
assert answer.total == 2
assert sum(n * answer.scores[w] for w, n in counts.items()) == 2
assert answer.scores.get("111", 0) == 0  # zero off the observed support
```

Provide a nonempty built-in dictionary of binary strings and positive Python
integer frequencies. Exclude the initial zero. Keep a common time step
within each record. For k observed word types of length m, the solver
matches k² pairs in O(k²m) character operations, sorts those pairs and
computes prices in at most k passes over them. Working storage is
O(k² + m) entries. Repeated occurrences stay compressed.

**Reuse the bound with care.** Different optimal scores can agree on the
total and disagree on a new record. This implementation assigns zero to
unseen words. If another system uses a different tie rule or assigns
credit to unseen words, preserve its full table for any comparison.
Verifying the same total cannot establish that two predictors agree.

For example, train on the single word `111`. Counting consecutive initial
ones and the returned sparse rule both earn the maximum of three. On
`100` the first rule earns one and the sparse rule earns zero. This
difference is observable before any statistical inference.

## Why two certificates agree

Prepend a zero to each word. A type i can be followed by j after a gap d
if the suffix of 0i left after d shifts matches the prefix of 0j. Use the
smallest **positive** such d, allowing an empty match. Charge c(i,j) ones
in the first d bits of 0i. This is an integer count. The proper overlap
rule applies even for a type followed by itself.

* **Upper bound.** The plan pairs copies of each type with successors,
  using its frequency as both its incoming and outgoing count. Decompose
  this balanced plan into cycles. Along each cycle place its words at
  the indicated gaps and repeat periodically. Each overlap is consistent,
  even across several neighbors, because consecutive equal-length blocks
  agree wherever they intersect. Every marked zero has its required word.
  Uniform random phase gives a stationary process. The score summed over
  marked zeros is bounded by the score over all zeros, hence by the ones
  charged to the cycle. Summing gives the plan cost.
* **Attainment.** The two price tables satisfy left[i] + right[j] ≤ c(i,j).
  Score i by the positive part of left[i] + right[i], assigning zero to
  absent types. In any periodic sequence, mark the zeros earning positive
  scores. Between two successive marks the number of ones is at least the
  minimum charge, including when the marks are farther apart than a word.
  Sum the price inequalities around the cycle. Every marked type contributes
  each price once. The same inequality holds for any stationary process
  because its length m+1 block frequencies form a balanced flow between
  length m prefixes and suffixes. Each finite balanced flow is a nonnegative
  combination of cycles.

The verifier checks both bounds against the same input and total. It does
not have to trust how the plan was chosen. Greedy matching takes the
longest available overlap. To see why it works, take that overlap U and
exchange two conflicting assignments. Their old overlaps form a suffix
and a prefix of U. Their intersection is a feasible overlap for the
remaining pair. The exchange preserves or increases the number of ones
saved. Repeat until a row or column is exhausted.

## Why the maximum cannot estimate prevalence on its own

With independent fair bits all eight three-bit words are equally likely.
For one record, choosing a rule **after** seeing its word gives the scores
0, 1, 1, 2, 1, 1, 2, 3 in binary order. Their mean is 11/8, above the true
odds of 1. On the same eight words one shared rule can score at most 7
in total. This example runs in `python -m rattle_evolve --check return_bound`.

An unreachable total rules out the proposed decision on these records
under this rule class. A reachable total does not validate a learned rule.
For inference, freeze the rule first and justify the sampling law, initial
conditioning, independence assumptions and uncertainty calculation on
new data. The highest-scoring rule may transfer poorly. If only a prefix
was recorded, do not fill in missing readings as zeros. If the target is
a time-dependent process, a different condition or a more restricted model,
reconsider the class before using this bound.

## Background and rollback

[Goldstein et al., Theorem 1](https://arxiv.org/pdf/1508.04448) discuss
extension of locally consistent blocks in one dimension. [Cazaux and
Rivals](https://doi.org/10.1016/j.jda.2016.05.001) study shortest cyclic
covers of strings. The quantity checked here counts a single symbol with
multiplicities. This implementation makes no linear-time claim.

Keep the prior environment to reproduce older results. Remove the call
or switch to that environment to withdraw this check. The package writes
no observation history.
