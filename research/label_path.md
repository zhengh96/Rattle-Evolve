# How often must an environment change to support repeated labels?

A sampler emits a label L and reports a configuration. Pick one fixed event on configurations. Code both the label and event X as ±1. Suppose the event has probability 0.75 under the plus label and 0.25 under the minus label, with both labels equally likely. The agreement E[XL] is at least 0.5 in this example.

~~~python
from fractions import Fraction as Q
from rattle_evolve.label_path import finite, stationary, reversible

d = Q(1, 2)
assert finite(d, 3) == 0
assert finite(d, 750) > Q(2, 25)
assert stationary(d) == Q(1, 12)
assert reversible(d) == Q(1, 4)
~~~

Each result bounds the expected fraction of adjacent observations at which X must change. A proposal allowing at most 5% changes in expectation is ruled out for 750 independent fair labels. Three independent fair labels alone cannot rule it out. The reversible calculation gives 25% under a stationary reversible Markov kernel with zero label moments at lags one and two. Independent refresh of the next label given the full previous state also suffices.

## Choosing the assumptions

If you only have a variance guarantee on the **total** label count, see the [finite variance and motion calculation](count_motion.md). It allows correlated labels in stationary reversible chains and accounts for fixed restart schedules. Its units differ from the single-event fractions below.

- Use `finite(d, n, epsilon=0)` for n labels. At every time require E[XL] ≥ d for the same signed event. Given each past label string of positive probability, including the empty history, require the next plus probability to lie within epsilon of one half. The rate denominator is n−1.
- If the label probability is unknown but fixed and the labels are iid, use `uncertain_bias(delta, n, minimum=a)` with an interval [a, 1−a]. Use a guaranteed conditional event probability difference for delta. Do not pass a bound on a product moment without checking marginal balance. For example, `uncertain_bias(Q(1, 2), 750, minimum=Q(1, 4))` gives a positive lower bound even when the single-step bound is zero.
- Use `stationary(d, epsilon=0)` for a stationary process with the conditional guarantee of `finite` for arbitrarily long strings. This is exact at zero epsilon when only the scalar agreement is specified.
- Use `reversible(d, lag_two_upper=0)` for a stationary reversible Markov kernel with fair labels, zero lag-one product expectation and a proven upper bound on the lag-two product expectation. A nonzero square root is rounded upward. Check reversibility at the recorded times. See the [construction](#exact-stationary-flip-probability).
- Use built-in integers or fractions.Fraction with built-in integer components. For a guaranteed lower bound d compare the returned value strictly against an upper budget. Round input evidence conservatively. One empirical autocorrelation estimate or a few observed label frequencies cannot certify the assumptions. If signs are not balanced, the probability gap alone need not equal E[XL].
- Count changes of the event on the actual reported observations. Count restarts or substitutions that change the event. A high required rate need not imply many atom moves or long wall time. A low rate does not establish accuracy, mixing or feasibility.

## Repeated labels and the minimum rate of change of one event

Let a jointly stationary process carry two signs $L_t,X_t$. The observed label stream is fair iid. $X$ codes membership in one event on a common observation space. Then $d=E[X_tL_t]$ is the conditional probability difference of that event. Choose orientation so $d\ge0$. In particular one can take the event where the first conditional density exceeds the second, giving total variation. The cost here is $q=\Pr(X_t\ne X_{t+1})$. No independence between an old hidden state and a new label is implied.

## The unrestricted stationary frontier

With no restriction beyond the scalar d, the least possible q is

$$
G(d)=\max\left(0,\sup_{k=1,2,\ldots}\frac{d-1/(k+1)}{k}\right).
$$

The k=1 term reproduces the two-time bound. Indeed a label flip requires either an X flip or at least one mismatch between X and L. For $2/(k+2)\le d\le 2/(k+1)$ the maximizing penalty is k. For d=0 use a constant. This frontier does not assert attainability for specified marginals of X or further physical constraints.

For any label string b and penalty $s\ge0$, let $M_n(s,b)$ maximize $\sum x_i b_i-s\sum_{i<n}1_{x_i\ne x_{i+1}}$ over all sign strings x. This offline maximum even covers hidden processes that know future labels. Write $F_n(s)=E_b M_n$ for n fair independent signs. Then
$$
 n d-s(n-1)q\le F_n(s).
$$
Stationarity can be replaced in this display by time-averaged agreement and change rates. The same display with $d-2\epsilon$ holds if the conditional probability of a plus given all previous labels is in $[1/2-\epsilon,1/2+\epsilon]$ at every step. Generate L and a fair iid b using common fresh uniforms at each step, then attach X from its original conditional law given L. The expected number of label discrepancies is at most $n\epsilon$. This requires the full observed history bound. If the guarantee stops after n labels, use only the finite bounds. For the additional adjacent-pair bound $q\ge d-1/2-\epsilon$ require $E[X_t L_t]\ge d$ at every time, since each label transition flips with probability at least $1/2-\epsilon$ and the two mismatch probabilities sum to at most $1-d$. This per-time requirement applies to the program. A conditional event probability gap equals agreement only under marginal balance, unless separately justified.

Computational details. For finite n it suffices to try integer penalties through n. From n on, a constant word achieves the optimum. Its expected agreement divided by n equals $\binom{n-1}{\lfloor(n-1)/2\rfloor}/2^{n-1}$ by binomial summation. Between consecutive integers the ratio $(n(d-2\epsilon)-F_n(s))/s$ is monotone or constant. Concavity of the numerator implies that once the ratio ceases to increase at integer points it never increases again. The implementation uses this stopping rule.

The optimal scores with ending signs + and − start at zero. Each update takes the better of staying and switching at cost s, then adds the signed field. Starting with clipped half-difference $z_0=0$, put $a=s/2$, $w_t=z_{t-1}+b_t$, $z_t=\operatorname{clip}(w_t,-a,a)$ and $o_t=(|w_t|-a)_+$. Clipping transfers the excess to the midpoint without changing the maximum. Hence
$$
 M_n=\sum_{t=1}^n o_t+|z_n|,\quad
 n=E z_n^2+s\sum E o_t+\sum E o_t^2.
$$
The second identity follows by expanding the square before and after clipping and using independence of the next field from previous labels. For integer k≥0 the overshoot is zero or one except possibly the first boundary crossing of a half-integer barrier, where it is one half. Thereafter z lives on the unit grid anchored at either barrier. Consequently $F_n(k)/n\to 1/(k+1)$, since the boundary corrections are bounded in n. This proves the lower bound by taking each k first.

The finite routine brackets the optimum by doubling and then uses binary search. Runtime can grow near the constant-word threshold. The search uses at most order $n^2\log n$ state updates in the worst case with integers of order n bits. Very long windows may be expensive.

## An unknown fixed label probability

Assume iid labels with a common $p\in[a,1-a]$ strictly between zero and one. At each time let the same event have conditional probability difference at least $\delta$ under plus versus minus. The probability that the event sign mismatches the label is at most $(1-a)(1-\delta)$. The probability of a label flip is at least $2a(1-a)$. Subtracting two mismatch bounds gives the adjacent contribution $2(1-a)(a+\delta-1)$.

For a second bound, retain each plus with probability $a/p$ and each minus with probability $a/(1-p)$ using fresh randomness independent of the original process. This is just a proof device. For $a>0$ the retained labels are fair iid conditional on the mask. Their count M has mean C=2na. The expected **total** agreement on retained positions is at least $C\delta$ by summing one-time expectations. Conditional agreement given a particular mask need not be the same. Changes on the retained subsequence never exceed changes on the full sequence.

The clipped recursion gives $F_m(k)\le m/(k+1)+(k+1)/4$ for integer k≥1, including the empty sequence. Indeed $\sum(o_t-o_t^2)\le1/4$ and $|z_m|-z_m^2/(k+1)$ is maximized on the clipping interval at $|z_m|=k/2$. Therefore

$$
q\ \ge\ \frac{C(\delta-1/(k+1))-(k+1)/4}{k(n-1)}.
$$

The routine maximizes this expression over integer k from 1 to n and returns the largest of it, zero and the adjacent bound. At a=0 it returns zero. No sharpness is claimed for this extension. It applies separately to a run conditional on a fixed bias if the assumptions hold under that conditioning. A selected subset of successful runs, a changing bias or history-dependent labels needs its own justification.

## Attainment when the environment need not be reversible

All finite-string scores are affine on $(k,k+1)$. In fact the clipped half-difference at every step is an integer or $\pm s/2$ plus an integer. The clipping decisions and terminal sign can change only at integer s, except ties throughout the interval. For one fixed noninteger penalty in this interval take the maximizing word, breaking ties deterministically. Its switch count equals minus the slope of the maximum, namely $M_n(k)-M_n(k+1)$ by continuity. Its raw agreement sum is $M_n(k)$ plus k times that count.

Join iid blocks of n fair labels and their maximizing words. Randomize the origin uniformly modulo n to get a stationary process. Block seams cost at most $1/n$ per step. As n grows the switch rates approach $1/((k+1)(k+2))$, and agreements approach $2/(k+2)$, for k=0,1,... . A convergent subsequence of the finite-alphabet process laws exists by diagonal extraction on cylinders. The limit preserves stationarity and the iid label law, and realizes these one- and two-site statistics exactly. Convex mixtures give each intervening point. This may require hidden memory or noncausal coupling. It does not construct a molecular sampler.

For a finite explicit counterexample, use blocks of three fair labels and let X equal their majority throughout the block. Use a uniformly random phase as above. Then d=1/2 and q=1/6. Such blocks can be generated by storing three labels and phase in a stationary finite Markov state. They give iid observed labels while violating the reversible requirement q≥1/4. A fixed bias with given-hidden-state freshness also excludes this example.

## Stronger assumptions

If the next label is independent of the full previous state, $E[X_t L_{t+1}]=0$, so $2q\ge d$. For a stationary reversible Markov kernel P it suffices to have $E[L_0L_2]=0$ because this is $||PL||^2$. The [lag-two result](#exact-stationary-flip-probability) also permits nonzero lag-two correlation at exact zero lag-one correlation. With first-order information alone it does not apply. If labels are generated by a conditional emission, the state must include the emission and the extended kernel must meet the assumptions. Reversible elementary moves in a fixed order need not give a reversible output kernel.

For arbitrary label proportion p in (0,1), define $\Delta=\Pr(X=+\mid L=+)-\Pr(X=+\mid L=-)$. Suppose the next label is independent of the previous full state. Under a stationary reversible kernel this is equivalent to zero lag-two covariance. Compare $E[X_{t+1}(1_{L_{t+1}=+}-p)]$ with $E[X_t(1_{L_{t+1}=+}-p)]=0$. By stationarity the two directions of X change have equal probabilities. Thus the difference is at most q for sign-valued X and equals $2p(1-p)\Delta$. In particular the sharp lower bound for any change of the full observation is $2p(1-p)\operatorname{TV}(P_+,P_-)$. To achieve it on finite support, draw the next label independently, keep the observation on a stay, and on a switch use a maximal coupling of the two conditional laws with its transpose in the reverse direction. Its edge law is reversible. All results concern the hidden state at the recorded times with no conditioning on accepted moves.

To see why finite windows and time symmetry alone are insufficient, draw n independent fair labels once and repeat them periodically. Let X always equal the majority sign of this word, resolving any tie by one independent fair coin. Every length-n window is iid. The joint process is stationary and invariant under time reversal, with $q=0$ and $d=E|\sum L_i|/n>0$. At n=3 it even has zero lag-two moment. Adding the word and phase to the state yields a Markov process whose transition kernel lacks detailed balance.

## Relation to existing theory

The score is the negative of a one-dimensional random-field Ising Hamiltonian with field magnitude one and ferromagnetic coupling s/2, less the constant coupling contribution. The clipped recursion agrees up to sign and update order with [Hamasaki and Nishimori, equations 9–11](https://arxiv.org/pdf/cond-mat/0403038#page=3). The spectral identity follows from [Aldous and Fill, chapter 3](https://www.stat.berkeley.edu/users/aldous/RWG/Book_Ralph/Ch3.S1.html). The present use concerns necessary rates for an observed label contract. We make no priority claim for the transfer matrix or extremal identities.

## Exact stationary flip probability

Let $P$ be a stationary reversible Markov kernel and $X,L$ state functions in $\{-1,1\}$. Assume $L$ is balanced, $E[XL]=d\in[0,1]$, $E[L_0L_1]=0$ and $E[L_0L_2]\le r$. For $r\ge0$, the minimum over all such systems is

$$
p_*=\min\Pr(X_0\ne X_1)
=\frac12\max\{0,2d-1,d-\sqrt{(1-d^2)r}\}.
$$

**Necessity.** Reversibility gives $\langle L,P^2L\rangle=\|PL\|^2$ in stationary $L^2$, so negative $r$ is infeasible. Write $u=E[X_0L_1]=E[L_0X_1]$. Then

$$
d-u=E[L_0(X_0-X_1)]\le 2\Pr(X_0\ne X_1).
$$

Lag one gives both $u=E[(X_0-L_0)L_1]\le E|X-L|=1-d$ and $u=\langle X-dL,PL\rangle\le\sqrt{(1-d^2)r}$. These inequalities hold even with additional hidden states or unbalanced $X$.

**Attainment.** For $d<1$ let $c=d-2p_*=\min\{d,1-d,\sqrt{(1-d^2)r}\}$. Use states $(A,L)$ with $X=AL$. Choose $(A_0,A_1,U)$ by the table below. Draw $L_0$ uniformly and independently, then let $L_1=U L_0$.

| $(A_0,A_1)$ | $U=+1$ | $U=-1$ |
|---|---:|---:|
| $(+,+)$ | $(1+d+c)/4$ | $p_*$ |
| $(+,-)$ | $0$ | $(1-d+c)/4$ |
| $(-,+)$ | $0$ | $(1-d+c)/4$ |
| $(-,-)$ | $(1-d-c)/4$ | $0$ |

All entries are nonnegative. Both columns sum to $1/2$, so lag one is zero. The edge law is symmetric since swapping endpoints leaves $U$ invariant and either endpoint label is uniform given the table cell. Divide by the first marginal to obtain a reversible kernel, with $\Pr(A=+1)=(1+d)/2$. Only the $(+,+,-1)$ cell flips $X$. Averaging $U$ at each endpoint type gives

$$
(PL)(A,L)=L\,\frac{Ac}{1+Ad},\qquad
\|PL\|^2=\frac{c^2}{1-d^2}\le r .
$$

For $d=1$, take independent fair labels over time and $X=L$. This gives $p_*=1/2$ at lag two moment zero. The table covers $d=0$ and $r=0$ directly. For $d\le1/2$, zero flips are possible exactly when $r\ge d^2/(1-d^2)$. The attaining chain may be reducible.

Background on symmetry of stationary edges and detailed balance is in [Aldous and Fill, §3.1, Eq. (3.1)](https://www.stat.berkeley.edu/users/aldous/RWG/Book_Ralph/Ch3.S1.html). The bound and construction above are derived here.
