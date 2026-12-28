# Can you skip the next matched pair?

Use this screen only if the pilot already requires its full work table and **all** paired leave-one-out tables to pass. This example can stop a candidate when **every** way to fill the unfinished rows would fail. It cannot approve a candidate. If the full record is needed for diagnosis or reporting, keep measuring.

Use Python 3.12 and the standard library. From this directory run `python test_gate.py`. The single file `gate.py` also works on its own. All examples here are synthetic.

~~~python
from fractions import Fraction
from gate import witness, verifies

rule = dict(n=4, rt=1, mean=Fraction(1, 100), kish=2, delete_one=True)
pairs = [(5, -5), (20, -20)]
assert witness(pairs, gap_only=True, **rule) is None
m = witness(pairs, **rule)
assert m is not None and verifies(pairs, m, **rule)
print(m)  # 0 is a valid certificate
~~~

Here the two best works alone leave a passing completion open. Including the second pair rules it out. With `[(5, -5), (5, -5)]`, a passing completion exists. The two examples have the same best works.

## Eligibility

- Plan an equal number `n` in each direction. Each observation is a matched pair, with equal weights. Feed **both works signed in the forward direction**. Negate reverse physical works first if they have the opposite convention. Use the same energy units for the works and the positive thermal energy `rt`.
- Each table balances its own Bennett acceptance ratio (BAR) equation. Require the one-sided mean of the Fermi weights to be at least `mean` and the effective count from these weights on **each** side to be at least the integer `kish`. The effective count is a concentration diagnostic. It does not correct for correlation.
- Set `delete_one=True` only if every simultaneous deletion is mandatory. Supply `kish=None` for an absent requirement. Never retrofit these requirements to obtain a rejection. Inputs are ordinary Python integers, finite floats or fractions. Floats are interpreted as their stored binary values.
- Check exactly at `n - kish` completed pairs. This implementation requires `kish >= 2`, `n >= kish + 2` and `0 < mean <= 1/(n-1)`. An inconclusive check returns `None`. Malformed or unsupported arguments can raise exceptions. Continue on `None`. A rational location in work units, even zero, certifies exclusion under the supplied rule. It need not be the BAR root.
- The check concerns observed values held fixed. A changed protocol, adjustable weights, unmatched deletions, revised works or a different root equation require a new analysis. The mathematical completion may be physically inaccessible. No conclusion about equilibrium, precision or actual time saved follows.

[Proof and numerical safeguards](PROOF.md) · [Return a check or correction](../../research/transfer.md). To remove the example, discard the standalone files. There are no package changes.
