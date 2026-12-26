# When buying another measurement can hurt

Suppose each item has three completed trial values. You want to test a fixed policy which sees one trial per item and decides where to spend a limited number of repeats. This is a retrospective decision audit. The evaluation target is a different trial, which may share the same bias. This procedure does not verify physical accuracy, equilibrium, comparable machine costs, or the effect of rerunning a real experiment.

## Contract

* Freeze the item order without consulting the outcomes. For each item provide three values and three corresponding priority scores. Each score may use only its own trial and fixed pre-existing information. Reserve entire families for evaluating a rule chosen on historical families. The code cannot detect leakage in the supplied scores.
* Assign the roles pilot X, repeat Y and target Z uniformly without replacement within each item. Draw these assignments independently across items. This is a convention on recorded observations, not an independence assumption about the measurements.
* Select exactly the requested number of items, highest pilot priority first. Earlier input row wins a tie. Predict (X+Y)/2 if selected, X otherwise. The loss is squared error against Z, averaged over items and all assignments. All repeats have unit price. A policy depending on other pilots beyond top-k ranking, shared physical pairing across items, unequal prices or nonlinear refits requires a different evaluator.
* Use nonempty matching sequences of triples of Python integers, finite floats or fractions. Use an integer budget from zero to the number of items. Floats denote their exact stored values. Results are fractions. No sampling seed or fitted model is required.

## What can be inherited

One researcher proposed rotating the assignments of outcomes relative to fixed priorities within every item. This removes the association with which particular pilot was observed while preserving how often each item is chosen. Another implementation used a descending sweep to count possible rank outcomes. This package combines both ideas. The decomposition does not identify causal effects of historical training, better models or larger research budgets.

For each potential pilot of a focal item, let b and c count rivals with respectively one and two of their three priorities ahead of it. Let d be the number with all three ahead. Remove the focal item entirely when counting rivals. The polynomial for the number of outranking items is

    z^d (2 + z)^b (1 + 2z)^c / 3^(b+c).

Summing coefficients below the budget gives the probability of buying conditional on this pilot. During a descending sweep each rival moves between four bins as its three priorities appear. This makes the probabilities accessible without enumerating all joint assignments. Integer sizes grow with batch size. The prefix table can store quadratically many integers. Use small or moderate panels.

For a given pilot x and remaining values y and z put a = x−y and b = x−z. Averaging over the two possible orders of y and z gives the reduction in loss

    g = a b − (a²+b²)/8.

Weight g by the conditional purchase probability and average over pilots and items. This is total gain. The result's probabilities are conditional on each pilot, in input order. Their sum divided by three equals the budget.

The mean of g over all three pilots of an item is half its sample variance. The no-purchase loss for the item is twice that variance. Multiplying the mean gain by the marginal purchase probability and averaging across items gives **between**. Equivalently, shuffle priority labels independently within each item. For an additive loss, averaging just the three common cyclic rotations gives the same expectation. **Within** is the observed gain minus between. Thus

    baseline − loss = between + within.

Between includes the benefit of uniform purchases. Subtract baseline × budget / (4 × item count) to compare the item choice against buying uniformly at random. A negative within term can outweigh positive between. For triples (−1, 0, 1) and (7, 7, 7), suppose a single repeat goes to the first item only if its pilot is zero. In that case buying raises its squared error from 1 to 9/4. The second item has zero error. The mean loss rises by 5/24, even though the shuffled policy improves it by 1/12.

## Verification and return

Install from a reviewed checkout with Python 3.12 or later. Run the independent exhaustive tests from the project root with `python3.12 -B -m unittest discover -s tests`. They cover shuffled controls, allocation ties, reversed gain, exact float interpretation and invalid data. A useful revision includes the parent version, a fresh synthetic reproducer, a direct enumeration for small cases and a comparison of actual decisions at a fixed cost. Preserve failures. Never include private trials, access tokens or sealed tests. Uninstall with `python -m pip uninstall rattle-evolve` in the dedicated environment.
