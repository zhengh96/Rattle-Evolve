# First possible exclusion with paired deletions

Suppose $n$ forward and $n$ reverse work values are planned in **matched** pairs. Use the same sign for both directions and measure energies below in units of $RT$. In each table separately solve for $m$ where the forward weights $\sigma(m-x_i)$ and reverse weights $\sigma(y_i-m)$ sum to the same number. Here $\sigma(t)=1/(1+\exp(-t))$. This is the equal-count [Bennett equation](https://arxiv.org/pdf/0910.2858#page=2), with each side divided by two relative to Eq. 2.

The pre-existing gate requires the full table **and every deletion of one matched pair** to have a one-sided mean at least $h$ and both effective counts $(\sum w)^2/\sum w^2$ at least the integer $K$. Assume $K\ge 2$, $n\ge K+2$ and $0<s=(n-1)h\le1$. This is a statement about finite records. No sampling or accuracy guarantee follows.

## Boundary

For fewer than $k=n-K$ observed pairs a passing finite completion always exists. At exactly $k$, compute the following functions separately on each known side at each trial $m$. Write $r=K-1$.

$$
A=\sum w_i,\quad B=\sum w_i^2,\quad
D=\sqrt{(1+1/r)(A^2-B)},\quad U=A+r\min(1,A+D).
$$

A completion by arbitrary finite real works passes all the tabular conditions **if and only if** the two functions $U_F,U_R$ cross at a value at least $s$. An exclusion certificate is any trial $m$ for which **both** functions are strictly below $s$.

### Necessity

Delete one unmeasured pair. At its balanced root average the remaining $r$ unknown weights on each side to $t$. Averaging preserves the sum and cannot decrease the effective count. The inequality $(A+rt)^2\ge K(B+rt^2)$ simplifies to $(t-A)^2\le D^2$. Thus each total is at most $U$. Since $A^2-B=2\sum_{i<j} w_iw_j$, $U$ is increasing in every weight. The two continuous functions are strictly monotone in opposite directions and cross once. Their smaller value is maximized there. If their crossing value is less than $s$, the crossing itself is a separating location. Conversely, if both are below $s$ somewhere, one side must stay below $s$ at every other location.

### Sufficiency with a common completion

At the crossing set each of the $K$ unknown weights on each side to that side's $t=\min(1,A+D)$. This is larger than every known weight, since there are at least two strictly positive known weights. Setting $t$ to the largest known weight would already produce at least $K$ tied maxima in the deleted table, giving an effective count strictly above $K$ because there are further positive weights. Thus $A-D<t$. If either side is capped at one, the common total exceeds $r\ge s$. Reduce both sides' respective $t$ by the same sufficiently small positive amount, keeping the sums equal and the strict ordering. Now all weights correspond to finite works via the inverse sigmoid. Freeze those works once.

Deleting any unknown pair gives the same balanced table. When a known pair is deleted, each side at the old location replaces a known weight with a larger one. At the new root the common sum is at least the smaller sum at the old location by monotonicity. Adding the final missing pair for the full table also preserves the required mean, since its two weights are each at least their respective previous mean. Both kinds of tables retain $K$ tied maximum weights per side at **every** root because shifting all logits preserves their ordering. Their effective counts are at least $\sum w_i/\max w_i\ge K$.

With fewer observations at least $K+1$ pairs remain. At an arbitrary location choose all missing weights on each side equal and sufficiently close to one. Every deletion retains at least $K$ tied maxima, and the sums at the chosen location exceed the required totals for all tables. The same argument at their separate roots applies.

## Cheap bound and arithmetic

If only the best works on each side are retained, replacing all known forward works by their minimum and all known reverse works by their maximum enlarges both envelopes pointwise. The new crossing lies at the midpoint. Identical readings attain this worst case among tables with the same two extrema. With gap $g=\min x-\max y$ and $u=\sigma(-g/2)$, exclusion requires

$$
\left[Kk+\sqrt{K(K-1)k(k-1)}\right]u<s .
$$

For a single side and $s\le1$, a capped branch is already too large for exclusion. Compare the uncapped expression by requiring $s-KA>0$ and $(s-KA)^2>K(K-1)(A^2-B)$. A known weight at least one half prevents this strict condition. At a trial between the best works, all distances have nonnegative sign.

The code caps dimensionless distances at 1024, rounds them down to multiples of $2^{-76}$ and halves as needed to reach 16 or less. The positive degree-48 Taylor sum lower bounds the exponential there. Undoing the halvings by squaring, with downward rounding after the sum and each square, preserves a lower bound. The resulting rational weights are upper bounds. Monotonicity therefore permits a strict rejection even without an accurately rounded balanced root. The cap, rounding and 64-step search can miss exclusions, particularly for tiny thresholds. Recheck the rational location against the original inputs. Conditioning, input rounding before this call and erroneous conventions remain the caller's responsibility.
