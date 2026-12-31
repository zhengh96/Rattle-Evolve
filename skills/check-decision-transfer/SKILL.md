---
name: check-decision-transfer
description: Audit whether a scientific acceptance, stopping or release rule survives a change of workflow. Use before reusing an earlier decision or when a report, result field and downstream action may disagree.
---

# Check the decision a successor will make

Start with the action at stake. Which observation allows it, which blocks it, and which merely helps explain the outcome? A correct calculation can answer the wrong question.

1. Trace the current call site back to the formula and the observations it actually uses. Pin both versions. Keep units, grouping, signs, missing data policy, comparison direction and equality. Check field types before conversion. A nonzero count, a nonempty string or a successful process exit cannot substitute for a Boolean verdict. If nobody consumes the reported flag, limit the claim to that flag. If code and the stated scientific target differ, report both.
2. Write down plausible competing readings before choosing examples. Include the old rule, a shortcut based on the summary, and changes to any term that could independently block the action. Retain actual cases, including failures. Determine the expected outcome from an independent reference for the question under review. Keep raw inputs and provenance locally. Do not let the proposed shortcut label its own test.
3. If the archive cannot separate the readings, change one factor while holding the others favorable. Test exact ties and the closest legal values on either side. Respect dependencies between inputs. Label constructed calls synthetic. An interface-level difference can matter even if no physical run is known to produce it. Never count it as an observed failure.
4. Recheck each selected example against the pinned rules. For each disagreement state which action would change. Withhold a transfer claim if an important interpretation remains unresolved. A finite example set only distinguishes the rivals tested. It cannot validate the scientific target, prove general equivalence or estimate a failure rate.

## Keep the smallest useful examples

For a small finite comparison, run `python3 -I scripts/select_cases.py < cases.json` from this skill's directory. Python 3.10+ is sufficient. The helper takes evaluated outcomes only. It does not load or execute other researchers' code.

~~~json
{
  "alternatives": ["skip_control", "strict_limit"],
  "cases": [
    {"id":"record","source":"recorded","cost":0,"expected":false,
     "answers":{"skip_control":false,"strict_limit":false}},
    {"id":"bad_control","source":"synthetic","cost":1,"expected":false,
     "answers":{"skip_control":true,"strict_limit":null}}
  ]
}
~~~

Here an archived failure explains neither difference. The synthetic case distinguishes skipping the control. The strict limit remains unresolved. Supply 1–16 named alternatives, unique case IDs, exact Boolean expectations and Boolean answers or null for unavailable readings. Exclude inputs with unknown reference answers and report the exclusions. If unknown is a distinct scientific outcome, use a different comparison that represents it explicitly.

Use nonnegative integer costs in one unit, additive per case. Use 1 throughout for the fewest cases. The helper minimizes cost, then count, then sorted IDs, for the alternatives distinguishable in the supplied table. Work grows exponentially with the number of alternatives. Shared setup charges and adaptive acquisition need a different cost model.

- `recorded_unresolved` lists the alternatives that all recorded cases together fail to distinguish.
- `unresolved` includes those still indistinguishable after adding the synthetic cases.
- `selected`, `cost` and `witness` give one optimal subset, its price and a differing case per covered alternative.

Return a minimal redistributable example when permitted, the action and the rule it tests, the independent check and the conditions under which to stop using it. On the next revision replay the old distinctions, then add the first example that changes a decision the old set missed. Keep restricted inputs and unseen evaluations out of the shared skill.
