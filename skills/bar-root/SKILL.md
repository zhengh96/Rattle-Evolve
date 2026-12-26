---
name: bar-root
description: Check a finite-sample Bennett acceptance ratio root or residual sign when floating-point probabilities saturate or samples are unbalanced.
---

Use an installation with rattle_evolve.bar. Confirm forward and reverse reduced work arrays and their sign convention before use. Use integer or Fraction inputs, repeated once per sample. Expand frequency tables explicitly. Keep the recorded words and any input conversion separate.

1. Record the finite-sample question, units, width, precision and step cap. This is a numerical check only. Do not use a narrow root interval as a confidence interval.
2. Call bracket(forward, reverse, width=width, bits=bits, steps=steps). If it returns None, retain the unresolved case. For an interval, call verify on the original samples and endpoints.
3. To audit a proposed answer d, call residual(forward, reverse, d, bits=bits). A positive lower bound puts d above the root. A negative upper bound puts d below the root. The bounds apply to a scaled residual. Report the scale with them. An interval straddling zero cannot prove convergence.
4. When a check fails, minimize a synthetic reproducer. Return a patch against the installed revision, a separate mathematical or numerical check, regression tests, costs and remaining limitations. Keep private data and unreleased evaluations out of the patch.

Remove the package with python -m pip uninstall rattle-evolve in the dedicated environment. No background process is installed.
