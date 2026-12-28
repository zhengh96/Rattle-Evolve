# Can missing links reverse a repeat decision?

A second run might help predict a third run while moving the prediction away from an external measurement. Keep the endpoints separate. Use [repeat](repeat-value.md) for the third run. Use `linkage.compare` for fixed external measurements when some row identities may still be unknown.

From this checkout, install with `python -m pip install .` in a clean Python 3.12+ environment. Run `python -m rattle_evolve --check linkage` for an offline example.

```python
from rattle_evolve.linkage import compare

values = [(1, 1, 7), (2, 2, 2)]
first = [(0, 0, 3), (2, 2, 2)]
second = [(0, 0, 0), (1, 1, 1)]
c = compare(values, first, second, budget=1)
print(c.bounds([1, 10], {}))        # -9/2 to 9/2
print(c.bounds([1, 10], {1: 1}))    # 9/2 to 9/2
print(c.value([10, 1]))             # 9/2
```

Each row has three archived trials. Independently permute their roles uniformly in each row. Rank rows by the priority for the observed pilot, higher first, breaking ties in original row order. For each of the top `budget` rows, average the pilot with a second trial drawn uniformly from the other two. Keep the pilot elsewhere. Freeze scores using only information available at purchase time, including that row's pilot. Both policies pay for the same count. Actual costs may differ.

The result is the first policy's expected mean squared error minus the second's. A strictly negative upper endpoint favors the first policy for every allowed assignment. A strictly positive lower endpoint favors the second. Zero precludes a strict guarantee. In this synthetic example the policies change the prediction only when the first row starts at 7. The first policy reports 4 there, the second reports 7. The contrast is the first reference minus 11/2. Linking the second row to 1 consumes the only copy of 1, so the first reference must be 10. With a spare 1 in the catalog this reasoning fails.

## Derivation and scope

For pilot x, repeat average r and fixed target y, the loss increment is
`r² − x² − 2(r − x)y`. Multiply by the difference in purchase probabilities conditional on the pilot, obtained from `repeat.evaluate`. Every ordered pair of distinct trial indices has probability 1/6. Summing and dividing by the row count gives `intercept + sum(weights[i] * y[i])`. The comparison uses the same target in both policies. It does not assume a common target across rows.

Supply a catalog of values and a mapping from zero-based row indices to verified values. Every linked row consumes one matching record. Duplicate values may represent distinct records. Remove linked rows and their records, then add zero weights for surplus records. Pairing sorted weights and sorted values maximizes the remaining sum. Swapping a reversed pair increases it by the product of the two nonnegative gaps. Reversing one list minimizes it. Both endpoints are attainable if all remaining assignments are allowed. The endpoints need not describe every intermediate value.

Use finite Python floats, integers or fractions. Comparisons are exact for the supplied numbers. For decimal data use `Fraction("0.1")` when that is the intended reference. A missing value, exhausted multiplicity or invalid row raises `ValueError`. Check units, identities and conventions separately. Restrictions on individual matches can make these bounds conservative. An incomplete catalog, shared records, outcome-dependent policies or changing the row order can invalidate the analysis. These bounds say nothing about the cost of finding links, the optimal query order, measurement bias or performance on new trials.

To check a change, compare with full enumeration in `tests/test_linkage.py`. Report the decision before and after verifying links, including any unchanged decision and the time spent verifying. Keep nonpublic records local. To remove this capability, reinstall the previous reviewed revision in a fresh environment. The original repeat API is unchanged.
