# From residuals to a simultaneous error bound for finite MBAR

This check accepts positive integer sample counts, a candidate vector and one row of **dimensionless reduced potentials** per observation. Each column must correspond to the same sampled state throughout. The multistate Bennett acceptance ratio (MBAR) balance equation follows [Shirts and Chodera, 2008](https://arxiv.org/abs/0801.1426). We bound numerical agreement with the root of a finite matrix. Statistical uncertainty and model error require separate evidence.

## Use the check

Run the example in the README after installation. Use Python integers and `fractions.Fraction` values. For a printed decimal, construct a fraction from the string. For the binary64 number actually stored, use `Fraction.from_float` and state the choice. Convert all energy units and temperature factors before calling. A common additive shift to one row or to the whole candidate does not affect the computation. Include each observation once per occurrence.

```python
from fractions import Fraction as F
from rattle_evolve.contrast import bound

rows = [(0, 0), (0, 0), (0, F(3, 32))]
report = bound([1, 2], [0, 0], iter(rows))
assert report.radius is not None and report.radius > F(1, 32)
```

Input vectors and individual rows must be lists or tuples. All counts must be positive and sum to the number of rows. Supply at least two states. Omit unsampled states only if the desired claim is restricted to sampled states. Missing cross energies, rounded temperatures, omitted observations, and wrong state identities cannot be recovered. The optional nonnegative `error` is a common absolute allowance for each reduced potential entry. The candidate stays fixed. No independence in a statistical sense is required.

`radius` is an inclusive upper bound, or `None` when the certificate fails. `within(t)` tests a strict tolerance and returns false if unresolved. A failed test alone never disproves a fit. `deficit` and `edges` expose the residual allowance and tree of separating-cut lower bounds, respectively. Edge labels are zero based.

## Reuse one row

Call `lower_row` for nominal probabilities at a fixed candidate. This lets a second method accumulate selected overlaps or check a different residual without depending on internal exponential routines. It does not apply a perturbation allowance or prove that the candidate solves any equations.

```python
from fractions import Fraction as F
from rattle_evolve.contrast import lower_row

row = lower_row([1, 3], [0, 0], [0, 0])
assert F(row.lower[0], row.scale) == F(1, 4)
assert row.missing == 0
```

For **any** subset of columns, sum their lower numerators, then divide by `row.scale` to obtain a lower probability bound. Add `row.missing` to the numerator before division for an upper bound. The missing mass is shared by the whole row. Do not renormalize the lower bounds or interpret a zero numerator as exact zero. Retain the scale with the numerators across versions. Counts use the same convention as the full fit even when checking just one row.

### Reweight a proposal and check it separately

For a proposed change in offsets, the common normalizer of the exponential multipliers cancels in each normalized row. Equal counts and zero energies give a convenient approximation to these relative multipliers. Multiplying and normalizing **lower bounds** can lose the bound. Use that step only for proposing a fit. Certify the proposed offsets again from the original rows.

```python
from fractions import Fraction as F
from rattle_evolve.contrast import bound, lower_row

rows = [(0, 1), (0, -1)]
old = [0, 0]
step = [0, F(1, 64)]
gains = lower_row([1, 1], step, [0, 0]).lower
weights = lower_row([1, 1], old, rows[0]).lower
trial = [a*b for a, b in zip(weights, gains)]
if not sum(trial):
    raise ArithmeticError("insufficient resolution for the proposal")
estimate = [F(x, sum(trial)) for x in trial]

candidate = [a+b for a, b in zip(old, step)]
check = bound([1, 1], candidate, rows)
if not check.within(F(1, 1000)):
    print("Do not accept this proposal at the requested tolerance.")
```

Here the rows are complementary and the exact fitted contrast is zero. The proposal exceeds the tolerance. Keep acceptance conditions in explicit branches. Python can remove assertions in optimized mode.

## Why it works

Write n for counts, k for the number of states, u for reduced potentials and f for the candidate. Each row p has probabilities proportional to nᵢ exp(fᵢ − uᵣᵢ). At the exact root each column sums to nᵢ. The objective is the sum of log row normalizers minus n·f. Its gradient is the column residual. Its Hessian is the sum of categorical covariance matrices, positive in every nonconstant direction because every weight is positive. Fix max f = 0. Then the log normalizers are bounded below, and −n·f grows without bound if any coordinate escapes to −∞. A minimizer exists and all its contrasts are unique. This applies also to each perturbed finite matrix.

Let lᵣᵢ be a computed probability lower bound and set

    R = Σᵢ max(0, nᵢ − Σᵣ lᵣᵢ)
    Wᵢⱼ = Σᵣ lᵣᵢ lᵣⱼ    for distinct i, j

For any set S let sᵣ be its row mass at f. Its count deficit is at most R. The sum of sᵣ(1−sᵣ) is at least the sum of W over edges crossing S. If S separates i and j, the direct edge crosses the cut, and each third vertex h supplies another crossing edge from the two-edge path through h. These edges are distinct. Thus every such cut has capacity at least

    Lᵢⱼ = Wᵢⱼ + Σₕ min(Wᵢₕ, Wₕⱼ),    with Wᵢᵢ = 0.

Sort the unknown corrections (root of the perturbed table minus f). For a gap g between consecutive values take S as the high side. With entry allowance ε, the new row odds of S are at least the old odds times exp(g−2ε), by comparing the smallest multiplier inside and largest outside. For x = g−2ε > 0 the resulting mass gain is at least sᵣ(1−sᵣ)(1−exp(−x)), hence at least sᵣ(1−sᵣ)x/(1+x). Summing rows gives R ≥ Lᵢⱼ x/(1+x) for every edge across that gap. When Lᵢⱼ > R this implies

    g ≤ 2ε + R/(Lᵢⱼ−R).

The inequality also holds when g ≤ 2ε. Choose a spanning tree. For any threshold t ≥ 0, m gaps larger than t split the ordered states into m+1 groups. At least m distinct tree edges run between groups, each crossing a gap larger than t. Thus the sorted gap sizes are bounded term by term by the sorted edge bounds. Their sum bounds the full range of corrections and therefore every contrast. The algorithm grows a maximum spanning tree on L to favor large capacities. Every processed vertex relabelling gives the same multiset of tree weights, since the number of chosen edges above each threshold is k minus the component count above that threshold. Any tree with all L > R would suffice. The method abstains if an edge fails this check.

## Numerical verification

Let U = 2¹²⁸. Subtract the maximum of fᵢ−uᵣᵢ before exponentiating. For gap d ≥ 128, U exp(−d) < 1. At zero the answer is exact. Otherwise reduce d by 2²⁰. The reduced argument lies below 2⁻¹³. Evaluate the degree-nine alternating Taylor polynomial at the argument rounded down to a multiple of 1/U. Horner rounding costs less than two integer units by geometric contraction. The argument rounding costs at most one more, and the truncation costs less than U·2⁻¹³⁰/10! < 1. Subtracting four units gives a positive lower bound within eight units. Each of twenty squarings, rounded down after division by U, at most doubles the previous error and adds one unit. The final error is bounded by 9·2²⁰ units. The code multiplies each lower exponential by its count, divides by an upper normalizer using that error, then rounds down again. All later comparisons are exact.

Computing W from m rows takes O(m k²) integer operations, followed by O(k³) for two-edge paths. Storage beyond the caller's input is O(k²) numbers. These counts exclude operand size. Weak overlap, a large residual or limited fixed-point precision can prevent certification. A three-state analytic control in [the oracle tests](../tests/test_contrast_oracle.py) shows why simply adding 2ε once to the nominal bound can fail. The remaining tests include all label orders of a sparse four-state example and an independent rational exponential check.

The residual, the lower bounds and the tree are computed together. Keep the original inputs and revision to reproduce a claim. To roll back, remove the isolated environment and reinstall the earlier reviewed revision. Return only redistributable examples and include a falsifiable independent check.
