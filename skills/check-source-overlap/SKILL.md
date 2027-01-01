---
name: check-source-overlap
description: Check whether an additive comparison changes sign when benchmark cases reuse observations or development sources. Use for retrospective sensitivity analysis with known source identities and whole paired cases.
---

# Can the choice of nonoverlapping cases reverse a comparison?

1. State the decision, matched quality criterion, signed difference, source definition and prior exposures **before** comparing outcomes. Keep failures in the ledger. If quality differs, missing outcomes are informative or costs interact across cases, resolve that design issue first.
2. Give each whole case the union of source IDs used by either method. Use stable, namespaced IDs across cases and development. Include ancestors if derived records carry exposure. Never salt the same source by method, filename or case. If lineage is unknown, stop or report separate explicit scenarios.
3. Run from this directory with Python 3.10+ and the standard library. The installed directory is `share/rattle-evolve/skills/check-source-overlap` under the environment prefix.

```sh
python -I scripts/panels.py <<'JSON'
{"exposed":["station:north"],"cases":[
  {"id":"winter","units":["station:north"],"delta":-9},
  {"id":"spring","units":["station:west","station:east"],"delta":3},
  {"id":"summer","units":["station:west"],"delta":-6},
  {"id":"autumn","units":["station:south"],"delta":1}
]}
JSON
```

Here delta counts extra sensor reads relative to a baseline at matched accuracy. Winter used a development station. The two largest remaining panels each have size two. Including summer gives −5 and including spring gives +4. Withhold a blanket savings claim and identify what new observations would resolve the conflict.

## Check the result

Use a nonempty JSON list of cases with unique string IDs, nonempty lists of string units and integer deltas on one exact scale. Declare `exposed` explicitly, using [] only for known absence. IDs match exactly. Normalize aliases upstream. Duplicate units within a case count once for overlap and leave its measured delta intact. A case touching an exposed unit is excluded directly. Other units in that case do not become exposed automatically.

Each remaining unit may appear in at most one selected case. Maximize **case count** first. Within all such panels the helper returns the lowest and highest total delta, breaking ties by lexicographically first sorted IDs. Verify each witness against the original ledger. Report both extremes, the number of panels, excluded IDs and eligible cases absent from every largest panel (`never_in_largest`). Zero eligible cases give zero panels and null extrema. No comparison survives.

These extremes describe sensitivity to selection. They do not estimate uncertainty or establish independence, coverage or a causal gain. Changing the unit or dropping cases changes the population. Keep the full comparison alongside the audit. Do not promote an outcome-selected panel to a test set. For mandatory strata, unequal target weights or shared setup costs, specify and solve the constrained problem separately.

The exact search splits disconnected groups and can take exponential time within a group. It refuses connected overlap groups above 20 eligible cases. For larger inputs use a binary optimizer such as [SciPy MILP](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html) with one variable per case, one capacity per unit, then fix the optimum count and solve both signed objectives. Check optimality and replay integer witnesses. For prospective splitting by similarity consider [DataSAIL](https://doi.org/10.1038/s41467-025-58606-8).

The two witnesses can share cases with each other. The CLI also obeys Python's integer-to-decimal conversion limit. Even with tiny groups, the number of panels can have thousands of digits. A conversion error means no report. Keep the limit in place and inspect smaller groups separately, or call `audit(data)` directly with Python integers.

Keep the input ledger unchanged. To revise the check, retain a shareable counterexample, add a regression against exhaustive enumeration and record which decision changed. Revert by removing this standalone directory or using your previous wheel.
