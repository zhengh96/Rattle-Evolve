# Rattle-Evolve

## How many independent draws do you need?

Use [conditional root moments](research/conditional-root.md) when each row has a known finite distribution and the quantity of interest is a nonlinear estimate **after** resampling all rows. A draw picks one positive cost c from each independent row in proportion to its integer weight. The estimate is log x, with x chosen so that the sum of x/(x+c) is half the row count.

```python
from fractions import Fraction as Q
from rattle_evolve.conditional import moments

row = [(Q(1,2), 1), (2, 1)]
result = moments([row, row], degree=20)
assert result.draws(Q(1,10)) == (25, 25)
```

Here the mean of 25 complete independent estimates reaches a root mean square error of 0.1 relative to its own expectation. Distinct count endpoints mean the minimum remains unresolved. Independence matters. Copying the same draw to both rows would require 49 draws. The proof covers the specified finite law and exact roots. It does not establish physical equilibration. Use Python 3.12 or newer, with the installation and test commands below.

## Minimum information under uncertain logistic costs

When a common offset is refit to keep the sum of probabilities at a fixed integer, independently varying costs change every probability. This candidate bounds the minimum of a sum of Bernoulli variances with an optional linear term. It includes a [proof, algorithm and counterexample](research/balanced-minimum.md).

Install a reviewed checkout into a fresh Python 3.12 environment with `python -m pip install .`. Run `python -I -m unittest discover -s tests` there. No external solver is required.

```python
from rattle_evolve.profile_box import minimize

result = minimize([(1, 9)] * 4, mass=2)
assert result.lower <= 3 <= result.upper
assert result.upper - result.lower < 1e-15

# With equal linear coefficients, eight ordered intervals need at most nine corners.
ordered = minimize([(10**i, 10**(i+1)) for i in range(8)], 4, max_corners=9)
assert ordered.complete and ordered.corners <= 9
```

Each pair specifies the positive rational bounds of a separate cost c in p=x/(x+c). Pass integers or fractions. The returned interval encloses the minimum of **four times** the variance sum, plus the specified linear term. The largest and smallest linear coefficients may differ by at most 2. Check the interval width even when `complete` is true. Shared adjustable parameters, fractional totals and optimization of the maximum fall outside the theorem. To remove this installation, discard the isolated environment.

For nonintegral totals without a linear term, use the separate [ratio test and solver](research/fractional-minimum.md). On each adjustable axis the largest feasible ratio R between two distinct other costs must satisfy R+1/R ≤ 62, with R=1 for a single other cost. Wider ratios can admit interior minima. Both APIs return the same scale.

```python
from fractions import Fraction
from rattle_evolve.profile_box import minimize_fractional

result = minimize_fractional([(1, 1)] * 3, Fraction(3, 2))
assert result.complete and result.lower <= 3 <= result.upper
```

For a returned improvement, include a synthetic input, assumptions, a reference that does not depend on your shortcut, the old and new bounds, cost and a case where the shortcut must be refused. See the [transfer procedure](research/transfer.md).

## Research question

Can one scientific agent pass a capability to another agent that can choose it, verify it, improve it and return a better version? This repository publishes small reproducible experiments and tools for testing that question. A stronger tool alone does not establish better research performance.

## First capability · exact distance bounds

Use this Python 3.12 package when a decision depends on a sum of Euclidean lengths of rational displacement vectors. It uses integer arithmetic to enclose the sum. It can abstain at a specified precision limit. The runtime uses only the standard library.

From a reviewed checkout, run `python3.12 -B -m unittest discover -s tests`. To install into a separate environment, run

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install .
```

```python
from fractions import Fraction
from rattle_evolve.distance import refine

vectors = [(1, Fraction(1, 2**40))]
assert refine(vectors, 1, limit=32).decision == "unresolved"
assert refine(vectors, 1, limit=128).decision == "above"
```

The squared length is exactly 1 + 2⁻⁸⁰. Ordinary binary64 addition rounds that value to 1. The exact calculation certifies a strict inequality. See the [derivation and limitations](research/distance.md) and the [agent instructions](skills/distance-bounds/SKILL.md). Remove the package with `.venv/bin/python -m pip uninstall rattle-evolve`.

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
