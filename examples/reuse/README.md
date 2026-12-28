# Can a previous run supply one new draw?

Suppose sampling a starting state is cheap and measuring its response is expensive. An earlier study drew m independent states from P and measured all of them. You want one state drawn from Q and its response. Both methods here can reuse an old measurement while preserving the marginal distribution of the new experiment.

**Check eligibility first.** Fix Q, the bank size and the decision rule independently of the bank. Use all m original entries, including duplicates. Independent state–response pairs with the same response law as the new experiment given the state suffice. More generally, given **all** the independent states, the response at each index must still have the new experiment's conditional law for its own state. Keep selection randomness independent of the measurements. A bank filtered by success, correlated snapshots or a change in the instrument can break these assumptions. Count spent work separately.

**One draw averaged over random banks.** The result need not have law Q given one particular bank. For example, with P = Q and one entry, `take` returns that entry every time. To get independent repetitions, use fresh independent banks and randomness. If Q must hold conditionally on a known file, reuse can have probability at most Q of its distinct stored states. For an atomless Q that probability is zero.

**Why all states matter.** Let two independent fair bits be the old states, with each response equal to the other bit. Given its own state, either response looks like a fair bit. Request state 1 with an independent fair response. Both `take` and `bounded` with C = 2 always return the right state. But only bank (1,1) returns an old 1, and only (0,0) draws a fresh response. The probability of returning a 1 is 3/8 instead of 1/2.

## Try it

Use Python 3.12 and the standard library. Copy [reuse.py](reuse.py) and [test_reuse.py](test_reuse.py) together, then run `python test_reuse.py`. This source example is separate from the packaged library.

~~~python
from fractions import Fraction
from random import Random
from reuse import bounded, take

rng = Random(13)
def draw_p():
    return rng.randrange(4)

def draw_q():
    return rng.randrange(2)

def ratio(x):
    return Fraction(2 if x < 2 else 0)

bank = [draw_p() for _ in range(4)]
old = [x*x for x in bank]  # Synthetic prior measurements.
out = bounded(bank, draw_q, ratio, rng, Fraction(2))
value = old[out.index] if out.index is not None else out.key**2
assert out.key in (0, 1) and value == out.key**2

# A separate experiment without a supplied global bound.
other = [draw_p() for _ in range(4)]
result = take(other, draw_p, draw_q, ratio, rng)
assert result.key in (0, 1)
~~~

Pass a normalized probability or density ratio w = Q/P as a `Fraction` with exact components. For `take`, return `None` only on Q-only states. P-only states have w = 0. The callbacks generate cheap keys with independent randomness. Run the expensive continuation only when the result has `index is None`. The sampler cannot check the distribution of the callbacks, the ratio or the history of the bank.

## Choosing a method

* **Certified envelope.** If Q has no mass outside P and w ≤ C everywhere, `bounded` accepts each entry with probability w/C until the first success and draws directly from Q on failure. Success at each step has mass Q/C. Reuse probability is 1 − (1 − 1/C)ᵐ. A tight bound can outperform the ensemble method. The largest observed weight is not a certificate.
* **No useful bound.** `take` uses one bank and independent, cheap auxiliary proposals. Its conditional probability of an old result is min(1, sum(w)/m). This does not promise optimal reuse among all possible samplers. Always check the price of the auxiliary draws.
* **Stop early if the opportunity is too small.** If only a fraction s of P lies in the support of Q, the chance of any usable old entry is 1 − (1 − s)ᵐ. Taking the first usable entry can bias the law when w varies within the support.

## Why the fallback is exact

Given weights with sum S, the probability assigned to old index i is wᵢ/max(m,S). Any remaining mass requests a fresh result. For a specified output y in the shared support, sum this mass over the m possible indices and integrate the other m−1 independent P draws. The old route contributes

    Q(dy) × E[min(1, m / (w(y) + sum of m−1 auxiliary weights))].

For each fresh attempt, propose y from Q along with m−1 new P draws. Accept with the **complement** of the factor inside that expectation. Always accept a Q-only y. The attempt contributes precisely the missing measure. Its total success probability equals the initial fallback probability f. On the fallback route repeat with fresh randomness until success, which gives the missing measure normalized by f. When f = 0 the route is never entered. This proves the marginal statement and covers disjoint supports.

When f > 0 the conditional expected number of attempts is 1/f, and the unconditional mean is one. The unconditional mean number of auxiliary P draws is m−1. These draws need no expensive measurements. If f = 0 no proposals are needed. If f = 1 one attempt suffices. For 0 < f < 1 the number of attempts has no fixed upper bound. Dropping slow jobs or replacing a late fallback by a plain Q draw can bias the result. Report failures and avoid this method under a hard deadline unless a separate argument justifies the stopping rule.

## Context and return path

This is an application of maximal coupling on an extended space. Compare Pᵐ with a mixture that replaces one uniformly chosen coordinate by Q. The mixture density ratio on the shared part is S/m. [SpecTr, sections 5–6](https://arxiv.org/abs/2310.15141) studies multiple proposals and a different sequential selection rule. [Corenflos and Särkkä](https://arxiv.org/abs/2201.09585) study coupled rejection sampling. [Importance mixing](https://arxiv.org/abs/1808.05832) discusses reusing costly evaluations after a distribution change. No priority or optimality claim is intended.

For a [replication or correction](../../research/transfer.md), report the sampling assumptions, whether the bank had already influenced the design, both routes, auxiliary draw counts and the full cost of previous measurements. Keep sensitive observations local. To roll back, draw a fresh Q state and run its continuation in a new experiment.
