# Estimating the chance of missing an event on a longer run

A **complete miss** means that the event never occurred at any observation of a run. Let $s_j$ be the probability of that outcome over $j$ observations, including the initial observation. The dynamics, cadence and event definition must stay fixed. Assume a finite Markov chain started at equilibrium and reversible there, with all nonconstant eigenvalues in $[0,c]$ for an independently justified $0<c<1$. Negative eigenvalues are excluded.

Use this method if only **one duration** $k$ was logged and the prediction horizon $h$ is at least $k$. You can supply a guaranteed interval on $s_k$. Alternatively, if you have $N$ independent runs started from independent equilibrium samples, count how many missed completely. The unit of replication is one full run. A branch sharing its initial configuration, overlapping windows and unrelated runs pooled across different protocols generally violate the model. No correction for these designs is provided.

## Tight propagation

Define $F_j(p)=p[c+(1-c)p]^{j-1}$. If $s_k$ is in $[a,b]$, the sharp lower and upper probabilities are

$$
a^{h/k},\quad F_h(q)\quad\text{where}\quad F_k(q)=b,\quad 0\le q\le1 .
$$

Both extrema hold simultaneously for all later horizons using a single respective model. In particular, do not raise an empirical miss fraction to the ratio of the durations as a point prediction. Even with an exact probability this gives only one end of the range.

**Lower limit.** In the stationary inner product write $P$ for transition, $D$ for the mask of miss states, $v=D1$ and $J$ for averaging. We have $J\preceq P\preceq cI+(1-c)J$. Put $T=DPD$. Then $s_j=\langle v,T^{j-1}v\rangle$. Since $T$ is positive semidefinite, Cauchy–Schwarz gives $s_j^2\le s_{j-1}s_{j+1}$ for $j\ge2$. Also $s_2\ge s_1^2$. With $s_0=1$ the successive ratios are nondecreasing whenever $s_1>0$, so $s_j^{1/j}$ is nondecreasing. If $s_1=0$, all positive-order probabilities vanish. Independent draws with miss probability $a^{1/k}$ attain the lower limit.

**Upper limit.** Let $\lambda$ be the largest eigenvalue of $T$ with unit eigenvector $u$. If $\lambda>c$, the upper operator inequality gives $\lambda\le c+(1-c)|\langle u,v\rangle|^2$. The spectral sum is nonnegative term by term, so

$$
b\ge s_k\ge \lambda^{k-1}|\langle u,v\rangle|^2
\ge \lambda^{k-1}(\lambda-c)/(1-c).
$$

The last function increases strictly from zero to one on $[c,1]$. It follows that $\lambda\le c+(1-c)q$, also true if $\lambda\le c$. Thus $s_h\le s_k\lambda^{h-k}\le F_h(q)$. For equality use a two-state chain that retains its state with probability $c$ and otherwise redraws it from equilibrium with miss probability $q$. For the endpoints zero and one use a constant readout. These constructions are witnesses within the mathematical class, not claims about a specific simulation.

## Statistical and numerical guarantees

For fixed event, durations, sample size and $0<\alpha<1$ set before observing outcomes, the complete-miss count is binomial with parameter $s_k$. The [Clopper–Pearson construction](https://doi.org/10.1093/biomet/26.4.404) inverts each tail at $\alpha/2$. For a realized count $x>0$ the lower limit solves $\Pr_p(X\ge x)=\alpha/2$. For $x=0$ it is zero. The upper limit is one minus the lower limit for $N-x$. At the true parameter the counts excluding it on either side have probability at most $\alpha/2$ per side by monotonicity. Propagation therefore covers $s_h$ with probability at least $1-\alpha$. It does not predict the outcome of one specific run. Choosing a cap from the same observed autocorrelation does not provide this guarantee.

All signs are exact integer comparisons. Binomial inversion uses the shorter of the two complementary sums, with the common power factored out. For $p=A/B$, one such numerator is $A^x \sum_{i=0}^{N-x}{N\choose i} A^{N-x-i}(B-A)^i$. Reflection and polynomial evaluation reduce repeated large-integer divisions.

A bisection grid of spacing $\delta=2^{-34-\mathrm{bitlength}(h)}$ rounds each binomial limit outwards. The lower propagation has derivative at most $h/k$. The upper derivative at $F_k(p)$ is

$$
\frac{F'_h(p)}{F'_k(p)}
=[c+(1-c)p]^{h-k}\frac{c+h(1-c)p}{c+k(1-c)p}
\le h/k.
$$

A second outward bisection on the realizing prevalence contributes at most $h\delta$, since $F'_h\le h$ and the same holds for the independent case. The total absolute numerical error in each endpoint is below $2^{-32}$. Clamping the upper result to $b$ is safe because a longer miss implies a shorter one. The guarantee is absolute, so tiny probabilities may be poorly resolved in relative terms. Exact integer powers can be expensive for large horizons and sample sizes. This is an offline check for small panels.
