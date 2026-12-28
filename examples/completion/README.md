# Can I certify a sampling saving before measuring everything?

A previous investigator supplies a fixed prediction for every member of a finite population. You need the mean of the new responses. Can fewer measurements plus a correction match the mean squared error of taking a larger direct sample? This audit returns a conclusion valid for **every completion** of the measured entries, or shows exactly why the available measurements leave it open.

Copy `completion.py` and `test_completion.py` together. Run `python3.12 test_completion.py`. The example uses the standard library. The predictions, labels and audit cost are your responsibility.

## One synthetic table, two different information sets

~~~python
from fractions import Fraction as F
from completion import audit

# Twelve items. Compare correcting three measurements with averaging six.
g = [0, 1]*4 + [F(1, 2)]*4
measured = dict(enumerate(g[:8]))
assert audit(g, measured, 3, 6, domain="unit").decision == "pass"
r = audit(g, measured, 3, 6, domain="real")
assert r.decision == "open"
print(r.best, r.adverse)

# Two contrary measurements suffice to reject the same prediction.
assert audit(g, {0:1, 1:0}, 3, 6, domain="unit").decision == "reject"
~~~

Use `unit` only if all responses are known to lie in [0,1]. To use a known common interval with positive width, rescale the responses and predictions by the same affine map. Use `real` for unrestricted finite responses. Supply ordered integer or Fraction predictions and a dictionary of measured values indexed from zero. Predictions may fall outside the response range.

- `pass` means the corrected design has no larger mean squared error for every completion. Equality passes.
- `reject` means it is worse for every completion.
- `open` gives two possible response tables. The prediction succeeds on `best` and fails on `adverse`. Both agree with every supplied measurement. The latter witness need not maximize the loss in the unbounded case.

The eight inspections in the example already cost more than six direct measurements. Charge inspections separately. The comparison describes two fixed sampling designs on the full table. It cannot be applied as a conditional risk guarantee after selecting a design or fitting the prediction on those same observations. Use the [split audit](../split_audit/README.md) to study its particular two-label training scheme on a complete table.

## How to verify the answers

Let $V(x)$ be the sum of squared deviations about the population mean, and let $N$ be the number of items. Given prediction $g$ and response $y$, use the population mean of $g$ plus the sample mean of $y-g$. Under simple random sampling without replacement of $a$ items its risk is $(1/a-1/N)V(y-g)/(N-1)$. For direct sampling of $b$ items use the same formula with $g=0$ and $a=b$. The budget constraint is $0<a<b<N$.

Write $k=a(N-b)/(b(N-a))$. Passing means $V(y-g)\le kV(y)$. Completing the square gives $V((1-k)y-g)\le kV(g)$. Each unknown transformed value has either the full real line or an interval of width $1-k$.

* To minimize scatter, minimize the sum of squared distances to all the intervals over a common center. For a fixed center, clip it into each interval. The derivative in the center is piecewise linear, monotone and changes formula at the endpoints. With unrestricted missing values, fill them at the measured transformed mean, or zero if none is known.
* A maximum on a box occurs at a corner by convexity. With a fixed number of upper endpoints, the total is fixed. Raising the largest lower endpoints maximizes the sum of squares. Sort once and scan those totals. With any unrestricted missing value, moving it far from the mean makes scatter arbitrarily large. These are $O(N\log N)$ arithmetic operations with $O(N)$ storage. Fraction bit costs depend on the input.

## When another kind of evidence matters

If one can turn a passing table into a failing one by changing **any single row**, a zero-error audit must inspect every row on that table. Suppose each failing table may be accepted with probability at most $\alpha$. For every critical row, accepting and missing it has probability at most $\alpha$, by running the auditor with the same randomness on the one-row alternative. If $s$ distinct rows have this property and at most $m<s$ can be inspected, the probability of accepting the original table is at most $s\alpha/(s-m)$. This applies to adaptive audits.

Even without such single-row alternatives, [a bounded example with a universal power ceiling](BOUND.md) shows a limitation of inspecting eight of 32 rows. Run `python3.12 check_bound.py` to check its rational inequalities. The script checks constants and polynomial signs. The argument about adaptive queries is a mathematical proof and has not been formalized in a proof assistant.

There is a constructive alternative if the original investigator can certify a bound $V(y-g)\le kV(g)$ **in advance**. Use the rescaled prediction $(1-k)g$. The completed-square test then gives a guarantee for this new prediction. Do not estimate the bound from just the rows that happened to be measured. Requiring the bound for all future responses in a specified class can be much stronger than needing good performance on a single table.

All impossibility statements assume every stated completion is admissible. A physical constraint linking rows, a calibrated distribution over tables, or extra measurements can change the decision. The method does not establish physical feasibility, give a cost-free data acquisition procedure or demonstrate an agent transfer benefit.
