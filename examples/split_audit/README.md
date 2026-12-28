# Can two new measurements improve a historical correction?

You have a fixed list of items with old measurements. A changed instrument or simulation can give different answers on those same items. Estimate the mean of the **new** values from a simple random sample without replacement. A separate audit, possible only after acquiring a complete validation table, tells you how well the procedure works at each budget.

Copy `split.py` and `test_split.py` to one directory. Run `python3 test_split.py` there with Python 3.12. No installation or other dependency is required.

## A synthetic decision that changes with budget

~~~python
from fractions import Fraction as F
from split import estimate, risks

old = [3, 2, 5, 6, 8, 10]

def adapt(i, j, a, b):
    difference = old[i] - old[j]
    slope = (4 + (a-b)*difference) / (4 + difference**2)
    return [slope*z for z in old]

# One possible sample. Supply no unmeasured labels here.
assert estimate(6, {0:3, 2:4, 4:6}, adapt) == F(20707, 4524)

# Audit only. These other measurements now cost money too.
new = [3, 2, 4, 7, 6, 9]
fixed = risks(new, lambda i,j,a,b: old)
adaptive = risks(new, adapt)
assert adaptive[3] > fixed[3] == F(11, 60)
assert adaptive[4] < fixed[4] == F(11, 120)
assert adaptive[6] == fixed[6] == 0
~~~

The adaptive slope shrinks toward one. At three purchases it raises the mean squared error, while at four it lowers it. A constant predictor gives the ordinary sample mean. Compare to that baseline, and charge for obtaining and aligning the old values.

## How to use it safely

- Fix the population, zero-based addresses and prediction rule before the sample. The old measurements can be wrong. Lost or swapped links can still increase error. Use a different analysis if you select which outcomes to measure, drop failures or change the rule after seeing your full sample.
- Give `estimate` a built-in integer size, a dictionary with at least three measured indices and a function. For each sampled pair i < j the function receives their indices and the new labels a, b as fractions. Return a list or tuple of predictions for every item, including two ignored entries. The function may use frozen auxiliary data and these two labels only. It must give the same predictions for this pair at every sample size and with any other sampled rows. The code cannot certify this condition.
- Give `risks` a complete list or tuple of labels and the same predictor. It returns the exact design MSE for every sample size from three through the whole population. This evaluates a frozen rule on that table. It does not estimate unobserved risk from the purchased subset, certify any single sample or guarantee transfer to another population.
- Use Python integers or fractions. For a finite stored float, `F.from_float(value)` captures its exact stored value. Convert auxiliary inputs too if you need exact predictor arithmetic. Prediction calls number n choose 2 in use and N choose 2 in audit. Apart from calls and rational bit costs, use takes O(n²N) work and O(N) extra storage, audit O(N³) work and storage. Keep this example for small validation panels.

## Why the comparison is exact

This uses the [subsampling Rao–Blackwell construction of Sanguiao Sande and Zhang, §§2–3](https://arxiv.org/abs/2003.11423v1). Given a uniform sample of size n from N items, first train on a uniform pair from that sample. Add the observed pair values to the predictions for the other N−2 items. Correct this total by N−2 times the mean residual on the remaining n−2 sampled items, and divide by N. Given the pair those remaining items are uniform among the nonpilots. The correction is unbiased, and averaging over all pairs of the acquired sample preserves that property.

For a triple T and a training pair inside T, subtract the mean residual over all nonpilots from the residual on the third item. Average the three centered residuals and multiply by (N−2)/N to get h(T). The estimation error is the mean of h over sampled triples. This follows by counting each choice of training pair and test item once.

For each t from zero through three, sum over t-element subsets the squared sum of h over triples containing that subset. Two triples with s shared items contribute to this moment with multiplicity s choose t. Invert this triangular relation to recover the sums of products for ordered triple pairs with each overlap. Such a pair uses 6−s items. Weight by its inclusion probability, (n choose 6−s)/(N choose 6−s), omitting impossible terms, then divide by (n choose 3) squared. Tests compare to exhaustive sampling including sizes smaller than six.

To roll back, stop using the predictor and return to a frozen baseline. For [a return report](../../research/transfer.md), include the sampling design, eligibility checks, budgets, measured acquisition costs, and cases where adaptation hurt. Keep sensitive data and evaluation materials local.
