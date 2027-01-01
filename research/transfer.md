# Can a recipient improve the tool?

## Proposed study

Before release to a recipient, freeze the tool version, task-family split, budget, independent checker, allowed evidence and decision criteria. Reserve whole new problems outside the training history. Keep solutions and private data out of shared packages.

Compare fresh agents, fixed written guidance, raw experience, generated assets and independently verified evolving assets. Give every agent the same task, model, time and solver access. Record actual compute, context, dependencies and any unmatched resources. Include the cost of creation and review.

1. Let recipients choose their approach. Record declared use of ideas separately from execution, and test withdrawal of runtime dependencies.
2. Have another reviewer verify the result and challenge assumptions. Count correct complete solutions, wrong acceptances, abstentions, time and intervention. Use the research problem as the statistical unit.
3. Invite the recipient to isolate a failure in synthetic form and propose a reusable change. Accept a change only after independent checks on new cases and regression checks on older tasks. Preserve negative results and the previous working version.
4. Run later tasks with fresh contexts and changed problem families. Compare against both frozen releases and a new agent. Disclose ties, unstable findings and costs.

## Can the next researcher recover the rule?

Use the [decision transfer skill](../skills/check-decision-transfer/SKILL.md) to find which examples distinguish the intended action from specific alternative readings. The installed copy is under `share/rattle-evolve/skills/check-decision-transfer`.

Cases with different answers can still share observations. The [source overlap skill](../skills/check-source-overlap/SKILL.md) reports how much an additive comparison varies across the largest sets of whole cases with no source in common. Inspect which populations disappear under each definition of source before interpreting the result.

For example, a telescope schedules follow-up only when the signal reaches its lower limit and an independent calibration is valid. If every old record has a weak signal, both “never schedule” and “use the signal alone” fit the archive. One borderline valid case can separate the real rule from never scheduling and from a strict cutoff. One strong signal with a failed calibration separates it from using the signal alone. Retain which cases were observations and which were constructed.

This is a finite, weighted version of a [teaching set](https://doi.org/10.1006/jcss.1995.1003) for one target. Each case covers the alternatives it contradicts. The helper keeps the cheapest subset for each coverage pattern. Equal coverage permits the same future choices, so more expensive prefixes can be discarded. For n cases and k alternatives there are at most 2ᵏ patterns per step. If an alternative agrees everywhere, even all examples together cannot distinguish it. The method says nothing about unlisted interpretations.

## What to record for a new problem

Before the outcome is known, state the decision, the alternatives, the evidence available to each recipient and what would change the choice. Pin the versions used. After independent evaluation, report the action taken, any failed attempt or abstention, the check that determined the result and the effect of removing the inherited method while retaining access to the same data.

Keep one cost entry per distinct run. Separate initial creation, verification, reuse and maintenance. A minimal entry can be as short as this synthetic example.

| Run | Stage | Decision | Resources | Source |
|---|---|---|---|---|
| example-A | Verification | Rejected a proposed shortcut | 12 CPU seconds, 8 seconds elapsed, token counts unknown | Synthetic illustration |

Where measured, include the model, input and output tokens, whether cached input is included, accelerator type and device time, peak memory and fees. Identify estimates. Keep unavailable values unknown. Count retries and failed runs once, avoid adding parent totals to included child totals, and report elapsed time separately from accumulated usage.

Link a contribution to its open research question with `Refs #number`. A working implementation may leave the question open. When evidence settles a question, record the applicable conditions, the outcome and what would justify reopening it. A negative answer is a valid outcome.

### Returning a change

Submit a small patch, the parent revision, a redistributable reproducer, an independent derivation or oracle, tests, costs and known failure cases. State which part was created by the agent and which part was supplied. Include a rollback command. Never send private traces, credentials, restricted inputs or evaluation answers. Keep unreviewed code isolated. No automatic installation of contributed changes.
