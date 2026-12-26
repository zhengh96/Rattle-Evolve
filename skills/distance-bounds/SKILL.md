---
name: distance-bounds
description: Certify a path length, a difference of path lengths or a signed sum of real square roots of rationals.
---

Use a reviewed Rattle-Evolve revision that includes the `paths` and `reference` modules. Record the version or commit and confirm the exact inputs. Distinguish a sum of lengths from the length of a sum, a squared norm, an optimization objective or a floating-point execution trace.

For two paths, call `rattle_evolve.paths.compare_paths(left, right, threshold=offset)` on sequences of displacement vectors. It compares left length minus right length minus offset with zero. For a signed sum, call `compare_roots(terms, constant=offset)` in the same module with pairs of rational coefficients and nonnegative rational radicands. Here the offset is **added**. Try a one-term check for the sign convention. Save the precision and rank limits, returned method and interval. An unresolved comparison has no certified sign. Do not silently increase limits. Rank can cost exponential work.

When an independent derivation gives √(a + b√d), check the closed interval with rattle_evolve.reference.contains_root(lower, upper, a=a, b=b, d=d). Record the derivation and exact inputs. A rounded reference can fall outside a correct interval. This comparison says nothing about whether the formula describes the intended physical quantity.

1. Record units, dimension, exact input convention, decision threshold and bit cap before comparing. Use integers and fractions.Fraction. Reject unknown input error.
2. Call rattle_evolve.distance.refine(vectors, threshold, start=8, limit=256) with the agreed cap. For bounds alone use enclose(vectors, bits=32). Every vector must have the same positive dimension.
3. Report lower, upper, bits and decision. An unresolved comparison must stay unresolved unless new evidence is supplied. For one vector, independently check the squared inequalities using exact arithmetic.
4. If the result exposes a gap, retain a minimal synthetic example. Return a versioned patch with an independent check and the old result. Do not install unreviewed changes.

For rollback, uninstall rattle-evolve in the dedicated environment. No network or persistent state is required at runtime.
