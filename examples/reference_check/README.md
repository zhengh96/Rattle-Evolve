# Which reference values must travel with a comparison?

Two methods predict the same quantity on each row. The reference may be reconstructed from replicates or imported from a summary. Before trusting the ranking, check units, signs, protocol, row identity and which values are genuinely plausible. This example answers two questions about weighted mean absolute error.

1. Could the ranking change within the stated reference intervals?
2. Among values already checked, what is the smallest set a successor needs to retain to establish the same strict winner?

Use Python 3.12 and the standard library. Run `python test_compare.py` in this directory. Copy `compare.py` alone to try a new panel. Inputs are integers or `Fraction` values. Use `Fraction("0.1")` for an exact decimal. All examples are synthetic.

~~~python
from compare import Pair, compare

rows = [Pair("a", 0, 2, 0, 2), Pair("b", 0, 1, 0, 1), Pair("c", 0, 1, 0, 1)]
assert compare(rows, {"a": 0}).high == 0  # A tie remains possible.
checked = {"a": 0, "b": 0, "c": 0}
result = compare(rows, checked)
assert result.winner == "left" and result.certificate == ("a", "b")
retained = {k: checked[k] for k in result.certificate}
assert compare(rows, retained).winner == result.winner
~~~

Each `Pair(key, left, right, low, high, weight=1)` has a unique nonblank string key, two **fixed** predictions, a closed reference interval and a positive weight. The reference is shared within each row. Every combination across rows must be possible for the bounds to be sharp. A common additive correction subtracted from both predictions can instead be added to the reference. Retain the original intervals, both predictions, weights and provenance along with checked values. Refit neither method during this check.

`low` and `high` bound **left minus right** mean loss after all supplied checks. A negative upper bound favors left. A positive lower bound favors right. A possible tie yields no strict winner and `certificate=None`. An empty tuple means no exact checks are needed. A certificate preserves the winner, possibly with a wider interval. If an interval cannot be justified, refrain from making a claim with that interval.

## Why it works

For row weight $w$ and predictions $a,b$, define $d(x)=w(|a-x|-|b-x|)$. For $a<b$ this is constant up to $a$, increases between $a$ and $b$, then stays constant. Exchanging the predictions reverses the sign. Thus endpoint evaluation gives the exact row extrema $l,u$. Add the extrema separately and divide by total weight. Independent choice within each interval makes both bounds attainable. Bounding the two losses separately would let them use different references. With predictions 1 and 2 and reference in $[-50,1]$, their difference is always $-1$ even though the individual error ranges overlap.

For a left win, checking $x$ reduces the unnormalized upper bound by $u-d(x)$. For a right win it raises the lower bound by $d(x)-l$. These gains are nonnegative and add. The largest $k$ sum to at least the gain of any other $k$ checks. Taking the shortest prefix that crosses zero **strictly** therefore gives minimum cardinality. Equal gains use ascending keys. Time is $O(n + m\log m)$ arithmetic and comparison operations for $n$ rows and $m$ checks. Rational bit cost varies.

## Where this stops

The certificate is retrospective. It uses the values obtained by past checks and cannot tell you which unknown value to buy next. Shared batch effects, correlated feasibility constraints or unequal verification costs may allow smaller or cheaper evidence sets. For coupled rows, a strict sign under a containing box still suffices. A possible tie in that box need not be feasible under the true constraints. No coverage probability, statistical significance or physical validity follows from this calculation.

For a different question about loss differences **in conditional expectation** under unbiased proxies, see [Hoga and Dimitriadis, Definition 1](https://arxiv.org/abs/2106.11104). Here the target is one finite panel, including possible systematic reference errors. Report a counterexample or an independently reproduced decision through [the measurement question](https://github.com/zhengh96/Rattle-Evolve/issues/29) using only material you can share.
