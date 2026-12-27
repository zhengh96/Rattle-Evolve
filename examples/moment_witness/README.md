# Which information should travel with a sampler?

A prior run saved the sampling law $Q$ and even the exact population second moment $C=\sum_i P_i^2/Q_i$ of the importance weights. A successor needs $\log E_P F$ for a newly specified positive function $F$. Could a small $C-1$ alone justify throwing away the underlying target?

Run these commands in this directory with Python 3.12 or later.

~~~sh
python witness.py
python test_witness.py
~~~

The synthetic example prints an excess of $1/3999999996$, yet two possible expectations are $3/2$ and $5/2$. Any point answer based only on the common $Q,C,F$ must miss at least one log expectation by at least $\log(5/3)/2$. This is a question about information retained, even with no estimation noise.

## Try a different event

Before discarding a finite target, take an event that could matter to the next measurement. Use positive integers or exact fractions for all numeric inputs. Supply the two probability vectors in the same state order, followed by the function and a membership mask.

~~~python
from fractions import Fraction as F
from witness import two_laws

p = [F(1, 6), F(1, 6), F(2, 3)]
q = [F(1, 4), F(1, 4), F(1, 2)]
candidate = two_laws(p, q, [1, 3, 8], [True, True, False])
if candidate is not None:
    print(candidate.other, candidate.ratio)  # uniform law, 3/2
~~~

Only the diagnostic needs a possible original $P$. A recipient with just a summary cannot assume they know it. A returned pair rules out uniform additive log accuracy $\epsilon$ if its ratio exceeds $\exp(2\epsilon)$ and both laws are admissible. Otherwise this test is inconclusive. If a pair would change the decision, keep the original factors or arrange to recompute the affected mass. In particular, check whether either law violates additional physical or fitting constraints. A known derivation of $Q$ from $P$ could distinguish them.

## Derivation

Write $r=P(A)$ and $d=\sum_{i\in A}P_i^2/(Q_i C)$. Multiply the weights on event $A$ by $1+t$ for $t>-1$ and normalize by $1+tr$. Dividing the new moment by the original one gives

$$
\frac{1+(2t+t^2)d}{(1+tr)^2}.
$$

Equating this to one gives the trivial root and, when $d\ne r^2$, the candidate $t=2(r-d)/(d-r^2)$. When $d=r^2$, the equation is linear with only the trivial root because $0<r<1$. The code discards invalid and uninformative roots and checks both normalization and moment equality directly. It searches only this one event rescaling.

For any integer $n\ge2$, give a rare state mass $1/n$ under $Q$ and either $1/(2n)$ or $3/(2n)$ under $P$. The other state takes the remaining mass. Both choices give $C-1=1/[4(n-1)]$. Setting $F$ to $1+n$ on the rare state and one elsewhere keeps the ratio at $5/3$ for every $n$. The observable changes with $n$. For fixed $Q,F$, weighted Cauchy–Schwarz bounds $|E_P F-E_Q F|$ for each candidate by $\sqrt{(C-1)\operatorname{Var}_Q(F)}$. The growing variance explains why the example works.

The [retargeting calculation](../../research/retarget.md) addresses a different quantity, the second moment after changing the target. This example uses only the Python standard library and runs from a checkout. Its synthetic output establishes no performance gain from inheriting an artifact.
