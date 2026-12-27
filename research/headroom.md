# Could an earlier decision have saved enough work?

A later researcher wants to optimize a binary experiment. Even a perfect search might save too little to repay its cost. Start with a complete log, including results that would have arrived after an early stop. Compare the existing decision with a lower bound on how many receipts any allowed rule needs. For a large archive, each log gets its own most favorable rule. That makes the bound deliberately optimistic.

## A synthetic example

Six tasks have permanent IDs. They need five hits for a positive answer. We can also use an earlier count if the combined false positive probability stays at or below one quarter under a fair coin. This high risk limit makes the small example easy to check.

```python
from fractions import Fraction as Q
from rattle_evolve.headroom import audit

bits = (1, 1, 1, 0, 0, 1)                 # indexed by launch ID
arrivals = (1, 3, 2, 5, 4, 6)             # one-based IDs in receipt order
base = audit(bits, arrivals, (), required=5, risk=Q(1, 4))
early = audit(bits, arrivals, ((3, 3),), required=5, risk=Q(1, 4))
assert base == (Q(7, 64), False, 5, 3)
assert early == (Q(11, 64), True, 3, 3)
```

The fields are the exact worst null risk, answer, number of receipts used and earliest possible receipt. The baseline needs both misses to rule out five hits. The second rule can stop after the first three IDs all hit. It spends more of the risk budget and changes the answer. If the original decision must be preserved in both directions, the baseline already stops as soon as logically possible.

## What is fixed?

* Under the null the planned bits are independent, with the same success probability at most `null`, a fraction strictly between zero and one. A success can take much longer or much less time than a failure. Receipt time conveys no trusted information about an unfinished label.
* The candidate test must accept every string with at least `required` hits. An extra pair `(k, b)` accepts if at least b of the first k launch IDs hit. The rule uses the union of all these events. Freeze the rule, launch order, risk and full sample size before observing any outcomes.
* Supply tuples of integers and a complete receipt permutation. At each receipt a positive answer is forced when any threshold has enough confirmed hits. A negative answer is forced when even treating every unknown as a hit misses all thresholds. These are the two extreme completions of an increasing event. Unknown tasks include those not yet launched. Changing the order of the IDs to match arrival times can invalidate the test.

## How the bound works

The complete rejection event is increasing, so its largest probability under the null is at the stated endpoint. For a fixed rule, propagate the remaining count masses one bit at a time. Remove all mass at or above the threshold for the current prefix. The total removed is the risk. Stopping when the answer is forced preserves that event under any receipt order.

Call the mandatory event F. For any extra look L in an admissible union, the probability of F or L cannot exceed the risk limit. With independent prefix and suffix counts, the **additional** mass of a look at length k is

```text
sum over h >= b of P(first k have h hits) * P(remaining n-k have fewer than required-h hits).
```

For each k find the smallest b that fits. If a rule can give an early positive answer then at least one such look, or F itself, can give that answer. Conversely a single feasible look together with F is allowed. No rule can give a negative answer before F becomes impossible. The rule using F alone attains this earliest negative. This proves the trace-specific minimum. The implementation uses exact integer masses, quadratic arithmetic-operation count and linear working space. Integer sizes increase with the horizon and the denominator of the null probability.

**Never use the minimum across rules as a live test.** With seven fair bits, six mandatory hits and risk limit 1/4, each of (3,3), (5,4) and (7,5) separately fits alongside the mandatory event. Their union has probability 37/128, above the limit.

## From receipts to costs

Apply the same nondecreasing cost schedule to both receipt counts. With w workers, an immediate initial dispatch and one replacement after each nonterminal receipt, the number charged at receipt t is `min(n, w+t-1)` when outstanding work is paid in full. Sum actual costs of those launch IDs. Stop searching if even the optimistic saving cannot cover development, verification and deployment. A promising bound still requires prospective testing. Changing the scheduler, cancellation policy, launch order or cost definition can change the conclusion. The bound does not cover general tests on arbitrary subsets or timing-based inference.

## Related work

[Lancewicki et al., Algorithm 6](https://proceedings.mlr.press/v139/lancewicki21a/lancewicki21a.pdf#page=6) use optimistic and pessimistic fills under reward-dependent delays. [Law et al., Section 2](https://arxiv.org/abs/1909.03017) discuss curtailing binary trials once the decision is certain. Here the additional question concerns what is attainable across a specified set of rules on the same log. See [the transfer procedure](transfer.md) for recording actual use and the cost of a revision.
