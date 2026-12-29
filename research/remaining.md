# Would exact averaging leave too much variance?

Suppose you could replace a noisy bounded response $Y$ by its exact conditional mean given retained inputs $W$. Before investing in that computation, check whether a predictor using $W$ already explains too much of the response. It can rule out a desired improvement without having to simulate the missing variables conditional on $W$.

For example, a fourfold reduction in per-draw variance requires

$$\mathrm{Var}(\mathbb E[Y\mid W]) \le \tfrac14 \mathrm{Var}(Y).$$

Use the same outer sampling law. The condition also applies to a replacement whose conditional mean given $W$ equals $\mathbb E[Y\mid W]$. A new sampling law, correlated draws, control variates that change the conditional mean and changes to the estimand need separate arguments. Nothing here prices the computation or measures the variance of a nonlinear estimator.

## An offline example

~~~python
from fractions import Fraction as Q
from rattle_evolve.remaining import first_rejection

# Synthetic replay. A visible switch determines the eventual response.
switch = [0, 1] * 30
soft = [Q(7 if s else 1, 8) for s in switch]
flat = [Q(1, 2)] * len(switch)
y = switch.copy()
print(first_rejection(y, [soft, flat], fraction=Q(1, 4)))  # 24
print(first_rejection(y, [flat], fraction=Q(1, 4)))        # None
~~~

The sequence is a deterministic arithmetic check. For a statistical interpretation, take fresh independent and identically distributed pairs of inputs and outcomes. Both predictors must be designated before the first draw. A return of 24 means the first 24 observations already suffice to reject the specified inequality under those assumptions. A weak predictor may return `None` even when the improvement is impossible.

## Collect the evidence

1. Define one response, normalized in advance to $[0,1]$. Fix $W$, the sampling protocol, predictors, fraction, significance level, stake and grid. Conditional on any historical training material, require one common iid law for the fresh pairs. Never treat adjacent simulation frames or multiple continuations of one shared start as independent draws without justification.
2. For each draw, reveal only $W$ to the predictors. Record their predictions before revealing $Y$. Then allow updates for subsequent draws. Store identifiers and, where possible, a negative control that changing a hidden input cannot change the information shown. The function cannot detect leakage.
3. Supply a list or tuple of observations and one equally long list or tuple per predictor in the same order. Keep every prefix, including mistakes. Use built-in integers or fractions. Rounding the response changes the claim. Every prediction $g$ must be in $[0,1]$ and satisfy $\lambda\max(g,1-g)^2\le1$ for the fixed stake $\lambda$. The default 1 works for any such prediction. With a larger stake, fix an admissible clipping rule before collecting data.
4. Use the first passing prefix or abstain. Do not pick the fastest predictor, tune on the same outcomes, change the retained variables after looking, or restart a failed test with the same error budget. For a new question report the decision, the costs and the sampling assumptions that actually held. See the [reuse guide](transfer.md).

## Why the check works

Set $r$ to the requested fraction, $m$ to the unknown true mean, and condition on the past. Each predictor $g$ is now a function of the visible input. Orthogonality gives

$$\mathbb E[(Y-g)^2] \ge \mathrm{Var}(Y)-\mathrm{Var}(\mathbb E[Y\mid W]).$$

Under the proposed inequality the right side is at least $(1-r)\mathrm{Var}(Y)$. Thus the factor

$$1+\lambda\left[(1-r)(Y-m)^2-(Y-g)^2\right]$$

is nonnegative and has conditional expectation at most one. For the true mean, each cumulative product starts at one and is a nonnegative supermartingale. Their equal mixture has the same property even for dependent predictors. Ville's inequality bounds the probability of ever reaching $1/\alpha$ by $\alpha$.

The mean is unknown. Split its closed unit interval into equal cells and replace the absolute distance to $m$ in every factor by the distance to the cell. This gives a lower bound for each possible mean in the cell. Require the average of the product bounds to reach the threshold in **every** cell at the same prefix. The arithmetic uses exact integer products with common denominators. A coarse grid may miss evidence. Cost grows with the number and bit lengths of observations, predictors and cells. Use short traces and modest denominators.

The risk argument is related to [Aufiero and Janson, Lemma 2.1](https://arxiv.org/pdf/2208.05885) with a predictor that only sees the retained variables. The sequential construction uses the betting principle of [Waudby-Smith and Ramdas, Proposition 2](https://arxiv.org/pdf/2010.09686). The specific online rule and rational checks above are derived here. No novelty or physical performance claim is implied.
