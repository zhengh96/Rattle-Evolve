# Can a cheaper label move lose on a combination of states?

At a fixed configuration, suppose one update redraws a label from its conditional distribution. A cheaper update proposes a label and uses a Metropolis–Hastings correction. Movement of each state indicator can look good even when a combination of states moves too slowly for the price. A successor can test this claim before accepting a new proposal.

## Try a synthetic case

Three equally likely labels lie on a path. The proposal stays in place or moves one step at an endpoint. An interior label moves either way with probability one half.

```python
from fractions import Fraction as Q
from rattle_evolve.flow import witness

s = Q(1, 2)
proposal = [(s, s, 0), (s, 0, s), (0, s, s)]
h = witness([1, 1, 1], proposal, move_cost=1, redraw_cost=2)
assert h is not None
assert h[0] - 2*h[1] + h[2] == 0
assert len(set(h)) > 1
assert witness([1, 1, 1], proposal, 1, 3) is None
```

Let D and G be half the mean squared change of a label function in one stationary step for the corrected move and the independent redraw, respectively. In this example, 2D − G equals (h₀ − 2h₁ + h₂)² / 9. Every nonconstant binary function passes the strict test. A linear trend such as (1, 0, −1) ties. Even checking all subsets would miss the tie.

## Interpret the answer

Use at least two strictly positive masses in the same order as the rows and columns of a nonnegative proposal q. Each row must sum to one. Self proposals are allowed. Use integers or `fractions.Fraction` for every input. Include rejected steps, shared overhead and any current energy query in the corresponding total costs. The two costs must be positive and in the same units.

Write p for the normalized masses, a for move cost and b for redraw cost. Sum over unordered pairs i < j.

- D(h) = Σ min(pᵢ qᵢⱼ, pⱼ qⱼᵢ) (hᵢ − hⱼ)²
- G(h) = Σ pᵢ pⱼ (hᵢ − hⱼ)² = Varₚ(h)

A returned vector is nonconstant and satisfies bD ≤ aG. To verify it independently, evaluate D from the pair flows and G by centering h under p. A return value of `None` certifies bD > aG for every nonconstant real h at this input.

Subtract the last coordinate of h from all entries. On the remaining coordinates, the test is positive definiteness of the weighted Laplacian for bD − aG. A positive pivot completes one square. At the first nonpositive pivot, set the current coordinate to one, later coordinates to zero and back-substitute to cancel previously completed squares. This constructs a witness including in the singular case. The algorithm uses cubic arithmetic operations and quadratic storage. Large rational numerators and denominators can make even small problems expensive.

## Reuse limits

The test concerns movement of observables at one conditional distribution. It neither checks how the masses were obtained nor bounds mixing time, effective sample size or error in a physical simulation. A periodic two-state flip can score well. Exact decisions on rounded inputs apply only to those inputs. A positive mass that rounded to zero must be recovered before using this interface. Preserve the label order, proposal, masses, price assumptions and returned witness when passing a decision on.

[Qin, Ju and Wang, Theorem 2](https://arxiv.org/pdf/2312.12782v4) give conditions for lifting conditional form comparisons to a random-scan chain. A finite set of recorded configurations alone cannot establish the required almost-everywhere bounds. For an independent check on small inputs see [the three-state determinant tests](../tests/test_flow_oracle.py).
