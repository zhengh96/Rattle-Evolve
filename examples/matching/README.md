# Does the pilot help match a plan to a run?

Use this when a researcher proposes shuffling the actions chosen after a short measurement. You want to know if matching each action to its own run helps predict **another** repeat. A shuffle can put the reference repeat in charge of choosing the action. Even excluding fixed points does not prevent that.

## Try an exact reversal

In this directory run `python3.12 -B test_matching.py`. This standalone source example needs only the Python standard library. Here are three synthetic runs. The first two pilots chose plan A and the third chose B. Each row gives the predictions obtained by applying A, A and B to that row, in the order of the pilots. Keep repeated columns to preserve action frequencies.

~~~python
from matching import audit
from fractions import Fraction as F

y = [0, 0, 1]
out = audit(y, [[2, 2, 0], [2, 2, 0], [2, 2, 1]])
assert out.own == 2
assert out.target == 3
assert out.distinct == F(5, 3)
assert out.shuffle == F(20, 9)
~~~

Lower squared loss is better. The chosen plan beats the average shuffle (2 versus 20/9), but loses to a plan from a separate pilot (2 versus 5/3). A shuffle still answers a descriptive question about reassigning this fixed portfolio.

The reversal also occurs in expectation with independent records. Draw three independent bits with probability 1/3 of one. In this synthetic model a pilot reveals its own bit. Choose A on zero and B on one. A always predicts 2. B predicts the evaluated row's bit. Each reference is its own bit. Across the eight possible samples the expected losses in the order above are 20/9, 26/9, 58/27 and 196/81. See `test_random_records`.

## Supply your own table

Pass ordered iterables of values. Direct mappings, sets and byte buffers are rejected. Iterators cannot be checked for provenance. Explicitly align the run IDs before dropping labels.

Use a separate call for each group of at least three comparable runs. Freeze the rule before evaluation. Let each run choose using only its own pilot and common fixed information. In row i, column k, supply the prediction for i under the action selected on k. Reference j has value y[j]. Supply every entry and keep the same ordering on all axes. Use Python integers or fractions. For stored finite floats, `F.from_float(x)` evaluates the exact stored value. Converting earlier cannot recover lost precision.

* **own** averages the squared error over i ≠ j with k = i.
* **target** substitutes k = j. This is a diagnostic of overlap.
* **distinct** averages over mutually different i, j, k. Compare own minus distinct to isolate matching at the same action frequencies. To measure the full value of pilot-based allocation, also compare own against a feasible fixed rule. It can be better to use that fixed rule even when matching helps.
* **shuffle** averages over all permutations of whole plans. For each i and j, k is uniform, so this equals (own + target + (n−2) distinct) / n. The implementation sums squared errors using first and second moments of y excluding i and subtracts the k = j terms where needed. It uses quadratic arithmetic work and linear extra space in the number of runs, excluding input storage and integer bit costs.

All four comparisons have identical mean action cost if each plan has the same cost wherever it runs. Include the pilot, any additional independent measurements, acquisition of the complete table and policy development when making a spending decision. Do not transfer the cost conclusion to varying prices without recalculation.

This is a finite-table identity. For independent identically distributed records and a fixed rule, the averages over distinct indices estimate their respective population expectations without bias. Shared preparations, pilot-dependent filtering, post-selection and incompatible source actions require separate treatment. Distinct indices alone cannot establish independence. The ordered pairs and triples are dependent observations. These figures are neither a significance test nor a way to impute missing counterfactuals.

[Fisher, Rudin and Dominici, §3.1](https://jmlr.org/papers/v20/18-760.html) relate switched loss and permutation importance to U-statistics. Here a second run supplies the reference, so a separate pilot needs a third index. To [report a reuse or correction](../../research/transfer.md), give the grouping assumptions, comparator and effect on the decision. Keep restricted tables local. Remove the example or return to the original fixed policy if its conditions fail.
