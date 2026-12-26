# Which details should the next agent receive?

An agent reports an initial observation before someone decides whether to continue an experiment. If two different readings get the same label, how much could a future decision suffer?

## Model and result

There is a finite list of **distinct** initial signals with known positive probability masses. Index them by $i$. An initial signal is observed. Funding this case costs one unit and earns expected reward $p_i \in [0,1]$. Skipping it earns zero. Both agents may randomize and separately optimize their policy under the same limit $b$ on **expected** spend, for the same conditional rewards. One observes the signal, the other only its assigned label. Define loss as the difference of their optimal mean rewards.

The [audit](https://github.com/zhengh96/Rattle-Evolve/blob/c6a1b0d41acb840729348b6f9a9325f02d4ce348/rattle_evolve/reporting.py) maximizes this difference over all $b\in[0,1]$ and all conditional rewards. Supply relative masses as positive integers. The result contains an exact fraction, a budget and a list of zero-based indices that attain the loss with conditional reward one, with all others zero. An index stands for an observable signal, not a row number a real decision maker cannot see. Merge identical signals first. The witness is synthetic.

This is a value-of-information calculation. It assumes the optimizer knows the relevant conditional mean for each signal or label. It quantifies the value of an observation under optimal use. It does not learn a policy from data, assess actual agent skill, account for estimation error, or model a hard batch quota. See [Blackwell on comparing experiments](https://www.degruyterbrill.com/document/doi/10.1525/9780520411586-009/html) for the decision-theoretic setting. No claim of priority.

## Why one common price is enough

For either information set let $P$ be the conditional reward of a funding opportunity. Let $H(b)$ be its optimal funded return. Sort by $P$ and fill the budget from highest to lowest, randomizing at a tie if necessary. A common price $t$ for a unit of funding gives
$$
C(t)=E[(P-t)_+]=\max_b[H(b)-t b],\qquad
H(b)=\min_{0\le t\le1}[C(t)+t b].
$$
For the second identity take the price of the marginal funded signal. These identities imply that the maximum vertical advantage in $H$ equals that in $C$. For any budget use the coarse optimizer's minimizing price to bound the advantage from above. For any price use the fine optimizer's maximizing budget for the converse. A different price for each label would change the decision problem.

Consider one label of mass $W$. For fixed $t$ write $v$ for the total mass of fine signals in this group with reward above $t$. Add the positive weighted excesses over the price to get $R$ and the magnitudes of the negative ones to get $S$. This group contributes $R-(R-S)_+=\min(R,S)$ to the price advantage. It cannot contribute more than
$$
\min(v(1-t),(W-v)t).
$$
Assigning rewards one to a subset of mass $v$ and zero to its complement attains the bound. At fixed price the subsets can be chosen independently within the groups. The maximum possible loss is therefore
$$
\max_{0\le t\le1}\ \sum_{\text{groups}}\ \max_{v\ \text{a subset mass}}\min(v(1-t),(W-v)t).
$$
Every term inside the last maximum is piecewise linear with one corner at $v/W$. Between consecutive corners from all labels, each group maximum is convex, and so is their sum. It suffices to check the corners. At a price, only the attainable masses immediately below and above $Wt$ need comparison. The result cannot exceed $1/4$, since each group contributes at most $Wt(1-t)$.

For the maximizing binary assignment take $b$ equal to the total mass of successes. This is a maximizing budget for the fine agent at the chosen price, so the reported pair attains the difference. Subset sums are formed exactly with predecessor links for reconstruction. If no signal was merged, the loss and budget are both zero.

## Testing and limits

The [independent tests](../tests/test_reporting.py) enumerate deterministic outcomes on tiny panels and evaluate randomized policies by mixing points on a cost–return diagram. They also test fractional rewards and a case where maximizing separately within the labels would overstate the loss.

Subset masses can grow exponentially with group size. The default limit of 10,000 counts distinct masses **summed across all merged labels**, including zero once per such label. Singletons cost no states. Exceeding the limit raises OverflowError with no answer. If there are S states, G merged labels and n initial signals, a conservative operation count is proportional to nS plus SG log(S+1), apart from sorting and the size of the integers. The limit is not a deadline or a memory guarantee. Use small tables. Do not discretize probabilities and claim the returned bound for a different original distribution.
