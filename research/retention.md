# What can a fixed-size archive answer later?

Suppose each record is expensive to keep. You already know its coefficients in several reports, but a later researcher will assign a measurement in [0,1] to it. Keep the coefficients for **all** records. If you already know the measurement and can afford to compute it everywhere, saving the full set of measured values may cost much less than saving the records.

## Choose the guarantee before discarding anything

For row vectors `v[i]` of a common dimension d and one label h[i] per row, the target is the vector sum of v[i] times h[i]. A negative coefficient is allowed. Use ordered nonzero integer vectors. If every vector has been scaled by a common denominator M, divide estimates and range endpoints by M and squared errors by M².

```python
from fractions import Fraction
from random import Random
from rattle_evolve.retention import plan

design = plan([(2, 1), (1, -1), (1, 2), (1, 1), (1, -2)], 2, max_size=3)
kept = design.sample(Random(91))  # reproducible demonstration only
observed = {i: Fraction(i, 4) for i in kept}  # fixed rule, even on omitted rows
estimate = design.estimate(observed)
ranges = design.bounds(observed)
assert design.lower <= design.worst
```

Choose the order, coefficients and partition independently of the unknown labels. Draw once, using fresh independent randomness in each block. Record the package version, the input rows and scaling, the exclusive right ends, the probabilities, the zero-based retained indices and the measurement rule. The full array of probabilities sums to one **within each block**. Use int or Fraction for the observed labels. To undo a trial, retain the original archive separately. A certificate cannot recover discarded records.

* **Question fixed independently of the draw.** The estimate is unbiased under repeated draws. The exact worst expected squared Euclidean error divided by d is `worst`. The binary population `witness` attains it. The error on one draw can be larger. The estimate can lie outside the possible range. Clipping changes the unbiasedness condition.
* **Question chosen using the draw.** Call `bounds` for the sharp range of each coordinate. For every omitted coefficient x, add min(0,x) to the lower end and max(0,x) to the upper end. Different coordinates may require incompatible missing labels to attain their endpoints. These are deterministic limits on this finite archive.
* **Scope.** All labels may vary freely in the unit cube. The minimax class allows any design-unbiased estimator using the retained values, with one draw per block, fixed positive inclusion probabilities, and a fixed partition. The search also optimizes the probabilities and the contiguous partition within the stated size limit. There is no claim for biased estimators, informative label models, sampling across arbitrary subsets, distribution shift or uncertainty beyond the finite archive.

## A small failure that changes the method

For four unit scalar coefficients and two consecutive pairs, sample one uniform index from each pair. The worst expected squared error for a fixed label vector is 2. If the researcher defines the label as membership in the observed sample, the true total is always 2 and the estimator always returns 4. Squared error is 4. The range [2,4] still holds. Even for the fixed vector (1,0,1,0), reusing one random offset in both pairs also raises the error to 4. Marginal probabilities alone cannot certify the implemented lottery.

## Why the bound applies to nonlinear unbiased estimators

Write s_i = 2h_i − 1, c = ∑ v_i / 2, and J_g for the selected index in block g. Let p_i be its inclusion probability. The midpoint Horvitz–Thompson estimator is

    H = c + ∑_g v[J_g] s[J_g] / (2 p[J_g]).

Write T for the true total. For independent draws, the expected loss is

    ∑_g ( ∑_{i in g} ‖v_i‖² s_i² / p_i − ‖∑_{i in g} s_i v_i‖² ) / (4d).

The error is linear in s, so its expected square is convex and a maximum occurs at a cube vertex. In each block choose signs a_i minimizing the squared norm of the signed sum. Denote this minimum by m_g. The attained worst risk W is the sum of (∑ ‖v_i‖² / p_i − m_g) / (4d) over blocks.

Now allow any coupling of the block draws with these marginals. Let A be any estimator unbiased for every population. Include any additional estimator randomness in the expectation. Write D = A − H. Take independent fair signs t_g and the population s_i = a_i t_g in block g. Conditional on the index tuple J, the observed signs Y_g are independent fair signs. Averaging the squared error of H over the t_g removes cross terms between blocks, giving W even for coupled draws.

To check the remaining cross term, consider a **different** population of fully independent fair signs S_i. For each i in g, unbiasedness for this full population family gives

    0 = E[S_i D(J, S_J)] = E[1{J_g=i} Y_g D(J,Y)].

If i was omitted, its sign is independent of the observation. If selected, the observed signs have the same conditional law as under group flips. Hence E⟨H,D⟩ = 0 under the group flips. Also E⟨T,D⟩ = 0 by unbiasedness conditional on the population. Therefore

    E ‖A − T‖² / d = W + E ‖D(J,Y)‖² / d.

This average lower-bounds the worst risk of A. Independent draws attain W with H. Any strategy attaining W must agree with H on all observable binary samples of positive probability. The argument does not require uniqueness at interior label values or uniqueness of the optimal coupling. An estimator that improves a particular binary task by changing those outputs must pay a worst-case cost at the same partition and marginals.

## Checking the optimization

For a fixed block, Cauchy–Schwarz gives min ∑ ‖v_i‖²/p_i = (∑ ‖v_i‖)², attained by probabilities proportional to the norms. Compute m_g by enumerating the signs with the first sign fixed. With S = 2⁷², let w_i = floor(S ‖v_i‖) by integer square root. Use max(0, (∑ w_i)² − S² m_g) as a lower cost. A prefix dynamic program chooses the minimum sum of lower costs among the feasible partitions. Divide by 4dS² to obtain `lower`. The implemented probabilities w_i / ∑ w_i give `worst` by exact rational arithmetic. The difference is an upper bound on suboptimality. The search is exponential in the largest block size, capped at 12. Use modest archives.

## Prior work

[Aronow and Lopatto, 2026, Theorems 1–3](https://arxiv.org/pdf/2605.20572) study a bounded scalar total, the midpoint estimator, orthogonality on binary outcomes and the role of pairwise independence. Their joint sample budget is in expectation. Here the independent signs are applied **per block** to an extremal sign pattern. This handles mutually exclusive inclusions within each block and several totals sharing one measurement. [Cohen](https://arxiv.org/abs/1509.07445) and [Cohen et al.](https://arxiv.org/abs/0803.0473) study related sampling objectives and designs. A result within this block family does not rank those other designs. No priority claim is made.
