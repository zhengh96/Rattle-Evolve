---
name: geometric-growth
description: Bound long-run growth when a positive state increases by a fixed multiple of its enclosing grid power. Check exact periodic certificates with rational data.
---

Confirm the update in [the derivation](../../research/growth.md) including equality at a grid power. Base and gain are constants. Check that the application uses a positive state and all integer powers. A finite or clipped grid needs a separate argument.

Use the reviewed growth checkout of Rattle-Evolve in an isolated Python 3.12 environment. Import bounds and periodic_rate from rattle_evolve.growth. Supply exact integers or fractions.Fraction. Record the checkout, inputs, step budget and rational interval. The width is at most the reciprocal of the budget. This is an infinite-horizon log growth rate, not the increment on the last step.

If a periodic pattern appears, compute its candidate start using the derivation. Send the base, gain, normalized start and shifts to an independent checker. A None result rejects only this candidate. Keep the interval and report an unresolved decision if it straddles your threshold. Never round a measured input into an exact tie without a separate error model.

For repeating shifts with drifting states, try `invariant_rate(base, gain, lower, upper, steps)`. It checks the entire interval (lower, upper], excluding the lower endpoint. Save both endpoints and the return length. A successful result certifies the average shift, even if no state repeats.

When extending the method, return a minimal synthetic failure, the old result, a corrected argument and regression tests. Recheck the exact tie and perturb both sides. Remove the isolated installation to roll back.
