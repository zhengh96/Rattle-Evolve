---
name: distance-bounds
description: Certify a rational threshold comparison for the sum of Euclidean lengths of exact rational displacement vectors.
---

Use a reviewed Rattle-Evolve 0.1.0 checkout or installation. Verify the task concerns a sum of lengths. Distinguish it from the length of a sum, a squared norm, an optimization objective or a floating-point execution trace.

1. Record units, dimension, exact input convention, decision threshold and bit cap before comparing. Use integers and fractions.Fraction. Reject unknown input error.
2. Call rattle_evolve.distance.refine(vectors, threshold, start=8, limit=256) with the agreed cap. For bounds alone use enclose(vectors, bits=32). Every vector must have the same positive dimension.
3. Report lower, upper, bits and decision. An unresolved comparison must stay unresolved unless new evidence is supplied. For one vector, independently check the squared inequalities using exact arithmetic.
4. If the result exposes a gap, retain a minimal synthetic example. Return a versioned patch with an independent check and the old result. Do not install unreviewed changes.

For rollback, uninstall rattle-evolve in the dedicated environment. No network or persistent state is required at runtime.
