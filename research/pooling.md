# When does a fixed historical contribution help?

Use this diagnostic to replay a fixed decision on calibration data. Suppose a scientist will get **one** new reading per case. Should the scientist blend it with a stored prediction? Reserve at least two repeats per calibration case. Specify the historical values, their weights, the direction of the contrast and the aggregation unit before inspecting the new readings. Include the cost of producing and checking the archive when comparing policies.

## Estimand

In one case write the raw reading as $d_i$, the adjustment as $k_i$ and the mean of the other readings as $t_i$. The function returns the exact arithmetic mean of

$$
(d_i+k_i-t_i)^2-(d_i-t_i)^2 = k_i^2+2k_i(d_i-t_i).
$$

The return type is `fractions.Fraction`, in squared measurement units. Lower is better. A zero score is a tie in this replay. Supply only Python integers or fractions, using consistent physical units. Convert measured decimals from their original text if their exact decimal values are intended. The calculation takes one pass over the current observations with a fixed number of accumulators. The integers inside the fractions can grow.

* `excess(current, history, weight)` uses $d_i=x_i$, $k_i=a(h-x_i)$. The fixed historical scalar $h$ gets weight $a$ in $[0,1]$.
* `paired_excess(pairs, history, weights)` takes pairs in recorded order, a pair of historical values and a pair of weights. Each pair is a tuple or list of two numbers. With $d_i=x_i-y_i$, apply $k_i=a(h-x_i)-b(g-y_i)$. Mixing the two sides separately and subtracting their losses discards a cross term. Unequal weights can change the prediction even if every observed difference is zero.

When $n$ readings have mean $m$ and sample variance $s^2$ with divisor $n-1$, the scalar score is

$$
a^2(h-m)^2 + ((n-1)a^2/n-2a)s^2.
$$

This follows from $d_i-t_i=n(d_i-m)/(n-1)$ in the scalar case. It also equals the average over all unordered pairs $x,y$ of

$$
a^2(h-x)(h-y)+(a^2-2a)(x-y)^2/2.
$$

The pair terms reuse observations. Counting them as independent replicates inflates precision.

## A forecast needs more assumptions

Condition on the history and fixed policy. For independent identically distributed current readings with mean $\mu$ and finite variance $\sigma^2$, the expected score is $a^2(h-\mu)^2+(a^2-2a)\sigma^2$. This is the difference in expected squared error for a **single** current pilot against an independent future observation with the same distribution. The future observation's noise cancels in the comparison. Training on the same repeats, changing weights after seeing results, deciding which cases to repeat based on pilot values or deploying a mean of multiple pilots changes the argument.

If the rows have the same marginal moments but mean off-diagonal covariance $c$, the bias relative to that independent future comparison is $2ac$. This follows directly by taking expectations in the unordered-pair formula. For paired rows, the analogous bias is $-2$ times the average of $\operatorname{Cov}(k_i,d_j)$ over $i\ne j$. Dependence within a row is allowed. If the cross-row dependence is unknown, report the observed replay and withhold the independent-future interpretation.

For an exact counterexample, draw two fair signs. Give each matching outcome probability $7/16$ and each opposing outcome $1/16$. With $h=0$ and $a=3/4$, their covariance is $3/4$. Expected replay excess is $+3/16$ but independent future excess is $-15/16$. The [tests](../tests/test_pooling.py) enumerate both probability spaces and check the arithmetic separately against direct losses.

## Reuse and return

Run `python3.12 -B -m unittest discover -s tests` in this checkout. For an independent check, build the other-readings mean afresh for each pilot and compare both squared errors. Record the source revision, acquisition units, grouping, weight rule, failure cases and whether the calculation changed a decision. For a proposed improvement, supply a redistributable synthetic counterexample and a check independent of the implementation. Keep proprietary observations and evaluation answers local. Revert to the previous pinned build to remove the diagnostic. These identities alone establish neither transfer across projects nor a gain in research ability.
